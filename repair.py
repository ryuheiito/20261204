#!/usr/bin/env python3
"""Experimental DioVISTA DEM repair with per-group validation and fail-closed output."""
import argparse, configparser, csv, gzip, json, re, struct, time, zipfile, hashlib
from pathlib import Path
import numpy as np
import rasterio
from rasterio.warp import transform as project
from rasterio.windows import Window

PAT=re.compile(r'(?:^|/)(dem(?:[1-4])?)/(10|11|12)/(?:[^/]+/)*(\d+)_(\d+)\.dem\.gz$',re.I)
DIMS={'dem':21,'dem1':41,'dem2':99,'dem3':197,'dem4':491}
OFFSET=10000000; SCALE=100.0

def parse_paths(s,root):
    out=[]
    for line in s.splitlines():
        line=line.strip().strip('"')
        if line and not line.startswith(('#',';')):
            p=Path(line);out.append((p if p.is_absolute() else root/p).resolve())
    return out

def read_cfg(p):
    p=Path(p).resolve();c=configparser.ConfigParser(interpolation=None)
    if not c.read(p,encoding='utf-8-sig'):raise FileNotFoundError(p)
    s=c['REPAIR']; zs=parse_paths(s['dem_zips'],p.parent);ts=parse_paths(s['source_tiffs'],p.parent)
    if not zs or len(zs)!=len(ts):raise ValueError('DEM ZIPs and GeoTIFFs must be paired in matching order')
    output=Path(s.get('output_folder','repair_output').strip().strip('"'))
    if not output.is_absolute():output=p.parent/output
    mode=s.get('mode','audit').strip().lower()
    if mode not in ('audit','repair','force_edge','force_all_valid'):raise ValueError('mode must be audit, repair, force_edge, force_all_valid')
    groups=set(x.strip() for x in s.get('dem_types','dem,dem1,dem2,dem3,dem4').split(',') if x.strip())
    levels=set(int(x.strip()) for x in s.get('levels','10,11,12').split(',') if x.strip())
    if not groups<=set(DIMS) or not levels<={10,11,12}:raise ValueError('Invalid DEM types or levels')
    tol=s.getfloat('tolerance_m',fallback=.15)
    if not 0<tol<=.5:raise ValueError('tolerance_m must be in (0,0.5]')
    edge_cells=s.getint('edge_cells',fallback=3)
    if not 1<=edge_cells<=20:raise ValueError('edge_cells must be 1..20')
    edge_policy=s.get('edge_policy','tile_or_source').strip().lower()
    if edge_policy not in ('tile_only','tile_or_source'):raise ValueError('edge_policy must be tile_only or tile_or_source')
    return list(zip(zs,ts)),output,mode,groups,levels,tol,edge_cells,edge_policy

def decode(blob,group):
    raw=gzip.decompress(blob)
    if len(raw)<64 or raw[:4]!=b'!DEM':raise ValueError('Invalid !DEM header')
    w,h=struct.unpack_from('<HH',raw,4)
    if (w,h)!=(DIMS[group],DIMS[group]) or len(raw)!=64+w*h*4:raise ValueError('Unexpected grid or payload')
    return raw,np.frombuffer(raw,dtype='<i4',offset=64,count=w*h).reshape(h,w)

def coords(tx,ty,rr,cc,w,level,crs):
    # Empirically inferred DioVISTA global tile indexing, not official specification.
    nx=10*(2**level);ny=5*(2**level)
    lon=-180+360*(tx+(cc+.5)/w)/nx
    lat=90-180*(ty+(w-rr-.5)/w)/ny
    x,y=project('EPSG:4326',crs,lon.tolist(),lat.tolist())
    return np.asarray(x),np.asarray(y)

def sample(src,x,y):
    """Read the small source window covering a DEM tile, not one I/O call per cell.
    Preserve rasterio.sample nearest-pixel (floor) semantics and original bounds test.
    """
    bounds=src.bounds
    inside=(x>=bounds.left)&(x<bounds.right)&(y>bounds.bottom)&(y<=bounds.top)
    out=np.full(len(x),np.nan,dtype=np.float64)
    ids=np.flatnonzero(inside)
    if len(ids):
        # Use inverse affine so this also works for non-square pixels.
        inv=~src.transform
        cols_f,rows_f=inv*(x[ids],y[ids])
        cols=np.floor(cols_f).astype(np.int64)
        rows=np.floor(rows_f).astype(np.int64)
        in_raster=(rows>=0)&(rows<src.height)&(cols>=0)&(cols<src.width)
        ids=ids[in_raster];rows=rows[in_raster];cols=cols[in_raster]
        if len(ids):
            r0=int(rows.min());r1=int(rows.max())+1
            c0=int(cols.min());c1=int(cols.max())+1
            # If a tile spans a huge raster area, avoid allocating a huge window.
            if (r1-r0)*(c1-c0)>4000000:
                out[ids]=[float(v[0]) for v in src.sample(zip(x[ids],y[ids]),masked=False)]
            else:
                block=src.read(1,window=Window(c0,r0,c1-c0,r1-r0),masked=False)
                out[ids]=block[rows-r0,cols-c0]
    valid=np.isfinite(out)&(out!=-9999)
    if src.nodata is not None and np.isfinite(src.nodata):valid &= out!=src.nodata
    return out,valid

def validate_group(z,entries,src,group,level):
    # Test nonzero encoded elevations against source across several tiles.
    errors=[];pairs=[];tested=0
    for name,tx,ty in entries:
        try:raw,a=decode(z.read(name),group)
        except Exception as exc:return False,{'reason':f'invalid_tile:{name}: {exc}'}
        h,w=a.shape; step=max(1,h//13)
        rr,cc=np.meshgrid(np.arange(2,h-2,step),np.arange(2,w-2,step),indexing='ij')
        rr=rr.ravel();cc=cc.ravel();v=a[rr,cc];keep=v!=0
        if not np.any(keep):continue
        rr=rr[keep];cc=cc[keep];v=v[keep]
        x,y=coords(tx,ty,rr,cc,w,level,src.crs);e,valid=sample(src,x,y)
        if valid.any():
            dif=(v[valid].astype(np.float64)-OFFSET)/SCALE-e[valid]
            errors.extend(np.abs(dif).tolist());pairs.extend(zip(e[valid].tolist(),((v[valid]-OFFSET)/SCALE).tolist()))
        tested+=1
        if len(errors)>=500:break
    if len(errors)<30:return False,{'reason':'too_few_reference_pairs','reference_pairs':len(errors)}
    err=np.asarray(errors);p=np.asarray(pairs)
    med=float(np.median(err));p95=float(np.quantile(err,.95));corr=float(np.corrcoef(p[:,0],p[:,1])[0,1]) if np.std(p[:,0])>1e-6 and np.std(p[:,1])>1e-6 else None
    # Conservative fail-closed thresholds. dem2/12 remains pilot-tested, others experimental.
    passed=med<=.15 and p95<=.75 and (corr is None or corr>=.90)
    return passed,{'reason':'PASS' if passed else 'reference_mismatch','reference_pairs':len(errors),'median_error_m':med,'p95_error_m':p95,'correlation':corr,'pilot_tested':group=='dem2' and level==12}

def repair_tile(blob,src,group,level,tx,ty,tol,mode,tile,writer,edge_dirs=(),edge_cells=3,edge_policy="tile_or_source",stats=None):
    raw,a=decode(blob,group);h,w=a.shape
    rr,cc=np.where(a==0)
    if not len(rr):return blob,0,0,0
    x,y=coords(tx,ty,rr,cc,w,level,src.crs);e,valid=sample(src,x,y)
    candidates=int(valid.sum())
    if stats is not None:
        stats["raw_zero_cells"]+=len(rr);stats["valid_source_zero_cells"]+=candidates
    if not candidates:return blob,0,0,0
    # The legacy rule takes the MINIMUM absolute difference among four nonzero
    # neighbors.  Vectorized indexing must preserve this exact rule.
    valid_ids=np.flatnonzero(valid)
    r=rr[valid_ids];c=cc[valid_ids];z=e[valid_ids]
    diffs=np.full(len(r),np.inf,dtype=np.float64)
    for dr,dc in ((-1,0),(1,0),(0,-1),(0,1)):
        nr=r+dr;nc=c+dc
        inside=(nr>=0)&(nr<h)&(nc>=0)&(nc<w)
        ii=np.flatnonzero(inside)
        if not len(ii):continue
        raw_near=a[nr[ii],nc[ii]]
        good=raw_near!=0
        ii=ii[good];raw_near=raw_near[good]
        if len(ii):
            dd=np.abs((raw_near.astype(np.float64)-OFFSET)/SCALE-z[ii])
            diffs[ii]=np.minimum(diffs[ii],dd)
    if mode=='force_all_valid':
        chosen=np.arange(len(r))
    elif mode=='force_edge':
        # Apply only along edges without an adjacent tile in this same DEM group/level.
        border=np.zeros(len(r),dtype=bool)
        if 'N' in edge_dirs: border |= (r>=h-edge_cells)
        if 'S' in edge_dirs: border |= (r<edge_cells)
        if 'W' in edge_dirs: border |= (c<edge_cells)
        if 'E' in edge_dirs: border |= (c>=w-edge_cells)
        if edge_policy=='tile_or_source':
            # Source coverage boundary: a DEM zero with valid source elevation
            # whose adjacent DEM grid point falls on an invalid source pixel.
            # Never synthesize elevations outside the valid GeoTIFF footprint.
            # The neighboring DEM cell center is approximated using the same
            # coordinate transform as the rest of this experimental tool.
            for dr,dc in ((-1,0),(1,0),(0,-1),(0,1)):
                nr=r+dr;nc=c+dc
                inside=(nr>=0)&(nr<h)&(nc>=0)&(nc<w)
                ii=np.flatnonzero(inside & ~border)
                if not len(ii):continue
                xx,yy=coords(tx,ty,nr[ii],nc[ii],w,level,src.crs)
                _,neighbor_valid=sample(src,xx,yy)
                border[ii[~neighbor_valid]]=True
        chosen=np.flatnonzero(border)
        if stats is not None:
            stats['eligible_edge_cells']+=int(len(chosen))
            stats['valid_source_outside_edge']+=int(len(r)-len(chosen))
    else:
        chosen=np.flatnonzero(diffs<=tol)
    if stats is not None and mode=="repair":stats["neighbor_pass"]+=len(chosen)
    if stats is not None and mode=="force_all_valid":stats["eligible_edge_cells"]+=len(chosen)
    replacements=[]
    for k in chosen:
        v=int(round(OFFSET+SCALE*float(z[k])))
        if v==0 or not -(2**31)<=v<2**31:continue
        replacements.append((int(r[k]),int(c[k]),v,float(z[k]),float(x[valid_ids[k]]),float(y[valid_ids[k]])))
    if stats is not None:stats['selected_for_replacement']+=len(replacements)
    if mode=='audit' or not replacements:return blob,candidates,len(replacements),0
    new=bytearray(raw)
    for r,c,v,z,xx,yy in replacements:
        struct.pack_into('<i',new,64+4*(r*w+c),v)
        writer.writerow([tile,group,level,tx,ty,r,c,0,v,z,xx,yy])
    if new[:64]!=raw[:64]:raise AssertionError('Header changed')
    delta=np.frombuffer(new,dtype='<i4',offset=64,count=w*h).reshape(h,w)
    if int(np.count_nonzero(delta!=a))!=len(replacements):raise AssertionError('Unexpected cell changes')
    blob_new=gzip.compress(new,compresslevel=6,mtime=0)
    if gzip.decompress(blob_new)!=new:raise AssertionError('Gzip roundtrip failed')
    return blob_new,candidates,len(replacements),len(replacements)

def run(cfg):
    jobs,out,mode,types,levels,tol,edge_cells,edge_policy=read_cfg(cfg)
    if out.exists():raise FileExistsError(f'Output already exists: {out}')
    for z,t in jobs:
        if not z.is_file() or not t.is_file():raise FileNotFoundError(f'{z} / {t}')
    out.mkdir(parents=True)
    overall=[];failed=False
    try:
        for job,(zpath,tpath) in enumerate(jobs,1):
            start=time.monotonic();folder=out/f'job_{job:02d}';folder.mkdir()
            with zipfile.ZipFile(zpath) as z,rasterio.open(tpath) as src:
                if src.count!=1 or src.crs is None or src.crs.to_epsg()!=32647 or src.dtypes[0]!='float32':raise ValueError('Expected single-band Float32 EPSG:32647 TIFF')
                files=[n for n in z.namelist() if not n.endswith('/')]; groups={}
                for n in files:
                    m=PAT.search(n.replace('\\','/'))
                    if m and m[1] in types and int(m[2]) in levels:
                        groups.setdefault((m[1],int(m[2])),[]).append((n,int(m[3]),int(m[4])))
                # Neighbors determined only from actual tile filenames (not rectangular bounds).
                neighbor_dirs={}
                for (d,l),entries in groups.items():
                    present={(tx,ty) for _,tx,ty in entries}
                    for name,tx,ty in entries:
                        missing=[]
                        # Tile index y increases toward south in the inferred global grid.
                        if (tx,ty-1) not in present: missing.append('N')
                        if (tx,ty+1) not in present: missing.append('S')
                        if (tx-1,ty) not in present: missing.append('W')
                        if (tx+1,ty) not in present: missing.append('E')
                        neighbor_dirs[name]=tuple(missing)
                approvals={};group_rows=[]
                for (d,l),entries in sorted(groups.items()):
                    ok,details=validate_group(z,entries,src,d,l);approvals[(d,l)]=ok
                    group_rows.append([d,l,len(entries),ok,json.dumps(details,ensure_ascii=False)])
                    print(f'Job {job}: {d}/{l} validation: {"PASS" if ok else "SKIP"} {details}',flush=True)
                with (folder/'group_validation.csv').open('w',newline='',encoding='utf-8-sig') as f:
                    w=csv.writer(f);w.writerow(['dem','level','tiles','approved','details']);w.writerows(group_rows)
                with (folder/'repair_changes.csv').open('w',newline='',encoding='utf-8-sig') as f:
                    wr=csv.writer(f);wr.writerow(['tile','dem','level','tile_x','tile_y','row','col','before','after','source_height_m','utm_x','utm_y'])
                    changed=0;changed_tiles=0;candidates=0;consistent=0;skips=[]
                    from collections import defaultdict
                    group_stats=defaultdict(lambda:defaultdict(int))
                    for i,n in enumerate(files,1):
                        clean=n.replace('\\','/')
                        if clean.startswith('/') or '..' in Path(clean).parts or ':' in clean:raise ValueError(f'Unsafe ZIP path: {n}')
                        dest=folder/clean;dest.parent.mkdir(parents=True,exist_ok=True)
                        blob=z.read(n);m=PAT.search(clean)
                        if m and (m[1],int(m[2])) in approvals and approvals[(m[1],int(m[2]))]:
                            try:
                                key=f"{m[1]}/{m[2]}"
                                group_stats[key]["processed_tiles"]+=1
                                result,c,cons,nchange=repair_tile(blob,src,m[1],int(m[2]),int(m[3]),int(m[4]),tol,mode,clean,wr,neighbor_dirs.get(n,()),edge_cells,edge_policy,group_stats[key])
                                group_stats[key]["changed_cells"]+=nchange
                                group_stats[key]["changed_tiles"]+=int(nchange>0)
                                candidates+=c;consistent+=cons;changed+=nchange;changed_tiles+=bool(nchange)
                                dest.write_bytes(result)
                            except Exception as exc:
                                dest.write_bytes(blob);skips.append([clean,str(exc)])
                        else:dest.write_bytes(blob)
                        if i%200==0 or i==len(files):
                            elapsed=time.monotonic()-start;eta=elapsed*(len(files)-i)/i
                            print(f'Job {job}/{len(jobs)} {i}/{len(files)} ({100*i/len(files):.1f}%) ETA {eta/60:.1f} min',flush=True)
                with (folder/'skipped_tiles.csv').open('w',newline='',encoding='utf-8-sig') as f:
                    w=csv.writer(f);w.writerow(['tile','reason']);w.writerows(skips)
                with (folder/'group_counters.csv').open('w',newline='',encoding='utf-8-sig') as f:
                    ww=csv.writer(f);ww.writerow(['group','processed_tiles','raw_zero_cells','valid_source_zero_cells','eligible_edge_cells','valid_source_outside_edge','neighbor_pass','selected_for_replacement','changed_cells','changed_tiles'])
                    for key,counts in sorted(group_stats.items()):ww.writerow([key]+[counts[k] for k in ('processed_tiles','raw_zero_cells','valid_source_zero_cells','eligible_edge_cells','valid_source_outside_edge','neighbor_pass','selected_for_replacement','changed_cells','changed_tiles')])
                summary={'job':job,'mode':mode,'edge_policy':edge_policy,'edge_cells':edge_cells,'zip':str(zpath),'source':str(tpath),'approved_groups':[f'{d}/{l}' for (d,l),ok in approvals.items() if ok],'skipped_groups':[f'{d}/{l}' for (d,l),ok in approvals.items() if not ok],'candidate_cells':candidates,'neighbor_consistent':consistent,'changed_cells':changed,'changed_tiles':changed_tiles,'tile_errors':len(skips),'status':'EXPERIMENTAL_NOT_VALIDATED_FOR_FLOOD_ANALYSIS'}
                (folder/'summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf-8');overall.append(summary)
        (out/'overall_summary.json').write_text(json.dumps(overall,ensure_ascii=False,indent=2),encoding='utf-8')
        print('COMPLETE',out)
    except Exception:
        (out/'INCOMPLETE_DO_NOT_USE.txt').write_text('Processing failed. Do not load this output.\n',encoding='utf-8');raise

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--config',default='settings.txt');a=ap.parse_args();run(a.config)

DioVISTA DEM Force Edge v5 - 試験版

v4の原因調査:
- v4のforce_edgeは隣接標高差0.15mの条件を既に使っていません。
- summaryのneighbor_consistentは変数名が不正確で、force_edge時には「選択された候補数」です。
- v4は「隣接タイルがない辺」から20セル以内のみを選択します。元GeoTIFFの有効/NoData境界がタイル内部にあれば対象外でした。
- 元GeoTIFFがNoDataの箇所は修復できません。

v5の変更:
- edge_policy=tile_only はv4と同じ境界判定。
- edge_policy=tile_or_source は、タイル外周に加え、DEM格子点の隣がGeoTIFFのNoDataになる位置も候補に含めます。
- group_counters.csv で、入力0、元TIFFに有効標高がある0、外周選択、変更セルをグループ別に記録。
- group_validation.csvで不合格のグループは従来どおり変更しません。
- 0.15m条件はmode=repairのみで使用。force_edgeでは使用しません。
- 元ZIPは書き換えず、別フォルダに出力します。

手順:
1. Python環境に numpy rasterio をインストール。
2. settings.txtのdem_zips/source_tiffsを対応順に指定。
3. まずmode=auditで python repair.py --config settings.txt
4. group_validation.csv、group_counters.csvを確認。
5. 別のoutput_folderを設定し、mode=force_edgeで試験。
6. 補正後のdataset.iniをDioVISTAで読み込み、標高と浸水挙動を検証。

注意:
- 元GeoTIFFの有効標高だけを採用します。NoDataは補間しません。
- タイル位置、標高換算式、ヘッダー項目はDioVISTA公式仕様ではなく推定です。
- 書き戻し時はヘッダーを保持しますが、未知の管理フィールドの意味は未確定です。
- 本版は洪水解析の本番用に検証されていません。
- 外周の0m溝を消せる保証はありません。入力範囲外に広がる溝は元GeoTIFFから復元できません。

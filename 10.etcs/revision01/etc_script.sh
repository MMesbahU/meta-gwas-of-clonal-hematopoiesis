## map files
for f in *.tar.gz; do echo "=== $f ==="; tar -ztf "$f"; done >> file_map.txt



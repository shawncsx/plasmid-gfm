#!/bin/bash
# 断点续传下载整仓：dl_repo.sh <repo_id> <dest_dir> [mirror]
REPO="$1"; DEST="$2"; MIRROR="${3:-https://hf-mirror.com}"
mkdir -p "$DEST"
FILES=$(curl -sL "$MIRROR/api/models/$REPO" | python3 -c "import json,sys; d=json.load(sys.stdin); print('\n'.join(f['rfilename'] for f in d.get('siblings',[])))")
echo "$FILES" | head -50
for f in $FILES; do
  case "$f" in
    *.md|.gitattributes|LICENSE*) continue;;
  esac
  url="$MIRROR/$REPO/resolve/main/$f"
  out="$DEST/$f"
  mkdir -p "$(dirname "$out")"
  remote=$(curl -sIL "$url" | grep -i '^content-length:' | tail -1 | tr -dc '0-9')
  for try in 1 2 3 4 5 6 7 8 9 10; do
    local=$(stat -c %s "$out" 2>/dev/null || echo 0)
    if [ -n "$remote" ] && [ "$local" = "$remote" ]; then break; fi
    curl -sL -C - --retry 5 --retry-delay 2 --retry-all-errors --connect-timeout 20 \
      -o "$out" "$url"
    new=$(stat -c %s "$out" 2>/dev/null || echo 0)
    echo "  $f try=$try $local -> $new / $remote"
    if [ -n "$remote" ] && [ "$new" = "$remote" ]; then break; fi
    if [ "$new" = "$local" ]; then sleep 5; fi
  done
  echo "done $f $(stat -c %s "$out" 2>/dev/null) / $remote"
done
echo "ALL DONE $REPO"
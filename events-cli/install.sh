#!/usr/bin/env bash
# Sextant Events, command line: install without root. Needs Node.js >= 18 (downloaded into this folder if missing).
set -e
cd "$(dirname "$0")"
NODE=""
if command -v node >/dev/null 2>&1; then v=$(node -p 'process.versions.node.split(".")[0]'); [ "$v" -ge 18 ] && NODE=$(command -v node); fi
if [ -z "$NODE" ]; then
  echo "Node.js >= 18 not found: downloading Node 22 into ./node"
  arch=$(uname -m); case "$arch" in x86_64) a=x64;; aarch64|arm64) a=arm64;; *) echo "unsupported CPU $arch"; exit 1;; esac
  curl -fsSL "https://nodejs.org/dist/v22.11.0/node-v22.11.0-linux-$a.tar.xz" -o node.tar.xz
  mkdir -p node && tar xJf node.tar.xz -C node --strip-components=1 && rm node.tar.xz
  NODE="$(pwd)/node/bin/node"
fi
cat > sextant-events <<EOS
#!/usr/bin/env bash
exec "$NODE" "$(pwd)/bin/sextant-events" "\$@"
EOS
chmod +x sextant-events bin/sextant-events
echo "Installed: $(pwd)/sextant-events  ($($NODE --version))"
"$NODE" -e "const c=require('./lib/core.js'); console.log('Sextant Events core', c.EV.VERSION, 'loaded; CPU threads available:', require('os').cpus().length)"

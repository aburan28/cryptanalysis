#!/bin/sh
set -eu

# Install the CPU-only GitHub release archive into a user-writable prefix.

repo=https://github.com/isogeny-labs/cryptanalysis
prefix=${PREFIX:-"$HOME/.local"}
tag=${1:-}

if [ "$tag" = --help ] || [ "$tag" = -h ]; then
    echo "Usage: install-cryptanalysis [cryptanalysis-vX.Y.Z]"
    echo "Set PREFIX to override the default installation prefix (\$HOME/.local)."
    exit 0
fi
if [ "$#" -gt 1 ]; then
    echo "Usage: install-cryptanalysis [cryptanalysis-vX.Y.Z]" >&2
    exit 2
fi

case "$(uname -s):$(uname -m)" in
    Linux:x86_64) platform=linux-x86_64 ;;
    Linux:aarch64|Linux:arm64) platform=linux-aarch64 ;;
    Darwin:arm64) platform=macos-arm64 ;;
    *) echo "No release archive for $(uname -s) $(uname -m)." >&2; exit 1 ;;
esac

download() {
    curl --proto '=https' --proto-redir '=https' --fail --silent --show-error --location "$@"
}

if [ -z "$tag" ]; then
    latest=$(download --output /dev/null --write-out '%{url_effective}' "$repo/releases/latest")
    tag=${latest##*/}
fi
if ! printf '%s\n' "$tag" | grep -Eq '^cryptanalysis-v[0-9]+\.[0-9]+\.[0-9]+(-[0-9A-Za-z.-]+)?$'; then
    echo "Invalid cryptanalysis release tag: $tag" >&2
    exit 2
fi
case "$tag" in
    *[!A-Za-z0-9.-]*) echo "Invalid characters in release tag." >&2; exit 2 ;;
esac
case "$prefix" in
    /*) ;;
    *) echo "PREFIX must be an absolute path." >&2; exit 2 ;;
esac

name="cryptanalysis-cli-${tag#cryptanalysis-v}-$platform"
archive="$name.tar.gz"
url="$repo/releases/download/$tag/$archive"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
trap 'exit 1' HUP INT TERM

download --output "$tmp/$archive" "$url"
download --output "$tmp/$archive.sha256" "$url.sha256"
expected=$(awk 'NR == 1 {print $1}' "$tmp/$archive.sha256")
if command -v sha256sum >/dev/null 2>&1; then
    checksum=$(sha256sum "$tmp/$archive")
else
    checksum=$(shasum -a 256 "$tmp/$archive")
fi
if [ "${checksum%% *}" != "$expected" ]; then
    echo "SHA-256 mismatch for $archive." >&2
    exit 1
fi

tar -xzf "$tmp/$archive" -C "$tmp"
"$tmp/$name/bin/cryptanalysis" version
mkdir -p "$prefix/bin" "$prefix/lib/cryptanalysis"
for binary in "$tmp/$name/bin/"*; do
    file=${binary##*/}
    if [ ! -f "$binary" ] || [ ! -x "$binary" ] || [ -d "$prefix/bin/$file" ]; then
        echo "Cannot install $file in $prefix/bin." >&2
        exit 1
    fi
done

payload=$(mktemp -d "$prefix/lib/cryptanalysis/$name.XXXXXX")
trap 'rm -rf "$tmp" "$payload" "${link_dir:-}"' EXIT
cp -R "$tmp/$name/." "$payload/"
chmod 755 "$payload"
link_dir=$(mktemp -d "$prefix/bin/.cryptanalysis.XXXXXX")
for binary in "$payload/bin/"*; do
    file=${binary##*/}
    ln -s "../lib/cryptanalysis/${payload##*/}/bin/$file" "$link_dir/$file"
done
# Keep the payload once publication starts so a partially updated set of
# links still runs if the process is interrupted.
trap 'rm -rf "$tmp" "$link_dir"' EXIT
for link in "$link_dir/"*; do
    mv -f "$link" "$prefix/bin/${link##*/}"
done
printf 'Installed cryptanalysis tools in %s\n' "$prefix/bin"

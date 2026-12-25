#!/bin/sh
# Remove this user's MultiScholaR installation (KIT-134 P4): the application of this version, and the
# menu entry and the icon unless another version is left (the entry then starts that one). The logs
# (~/.config/MultiScholaR/logs) and the run folders (~/.local/state/multischolar) are left; delete them
# yourself if you no longer need them.
set -eu

here="$(cd "$(dirname "$(readlink -f "$0")")" && pwd -P)"
data="${XDG_DATA_HOME:-$HOME/.local/share}"
case "$here" in
    "$data"/multischolar/*) ;;
    *) echo "uninstall.sh: run the copy inside the installation ($data/multischolar/<version>)" >&2; exit 1 ;;
esac

installed="$(readlink -f "$data/multischolar")"
for exe in /proc/[0-9]*/exe; do
    case "$(readlink "$exe" 2>/dev/null || true)" in
        "$installed"/*/app/multischolar*)
            echo "uninstall.sh: MultiScholaR is open. Close it, then run uninstall.sh again." >&2
            exit 1
            ;;
    esac
done

version="${here##*/}"
rm -rf "$here"
rmdir "$data/multischolar" 2>/dev/null || true

# The menu entry belongs to the version installed last: where that one is gone, it goes to the newest version left.
entry="$data/applications/multischolar.desktop"
newest="$(for other in "$data"/multischolar/*/; do
    other="${other%/}"
    if [ -x "$other/multischolar" ]; then echo "${other##*/}"; fi
done | sort -V | tail -n 1)"
if [ -z "$newest" ]; then
    rm -f "$entry" "$data/icons/hicolor/512x512/apps/multischolar.png"
elif [ -f "$entry" ] && grep -qF "Exec=\"$here/multischolar\"" "$entry"; then
    sed -e "s|$data/multischolar/$version/multischolar|$data/multischolar/$newest/multischolar|g" \
        -e "s|(MultiScholaR $version)|(MultiScholaR $newest)|g" "$entry" >"$entry.new"
    mv "$entry.new" "$entry"
    echo "The applications menu now starts MultiScholaR $newest."
fi
if command -v update-desktop-database >/dev/null 2>&1; then
    update-desktop-database "$data/applications" >/dev/null 2>&1 || true
fi
echo "MultiScholaR $version was removed."
echo "Kept: your project folders, the logs (${XDG_CONFIG_HOME:-$HOME/.config}/MultiScholaR/logs) and working files"
echo "(${XDG_STATE_HOME:-$HOME/.local/state}/multischolar). You can delete the last two."

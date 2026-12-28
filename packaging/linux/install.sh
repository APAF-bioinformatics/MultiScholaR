#!/bin/sh
# Install MultiScholaR for the current user (KIT-134 P4, D2): no administrator rights, no FUSE,
# nothing downloaded. Run it from the unpacked archive:
#     ./install.sh
# It copies the application to ~/.local/share/multischolar/<version>, adds a menu entry and an
# icon, and puts uninstall.sh beside the application. Needs glibc 2.35 or later (Ubuntu 22.04,
# Debian 12, Fedora 36 and later; D1) and the program /usr/bin/which (M25).
set -eu

here="$(cd "$(dirname "$0")" && pwd -P)"
version="$(sed -n 's/^ *"release": *"\([^"]*\)".*$/\1/p' "$here/VERSION.json" | head -n 1)"
[ -n "$version" ] || { echo "install.sh: cannot read the version from $here/VERSION.json" >&2; exit 1; }
if [ "$(id -u)" -eq 0 ]; then
    echo "install.sh: run this as yourself, not as root: MultiScholaR installs for one user" >&2
    exit 1
fi

glibc="$(getconf GNU_LIBC_VERSION 2>/dev/null | awk '{print $2}')"
case "$glibc" in
    2.3[5-9]* | 2.[4-9][0-9]* | [3-9].*) ;;
    *)
        echo "install.sh: this system's C library is ${glibc:-unknown}; MultiScholaR needs glibc 2.35 or later" >&2
        exit 1
        ;;
esac
# Decision M25: /usr/bin/which is needed by the bundled R (the launcher refuses to start without it).
if [ ! -x /usr/bin/which ]; then
    echo "install.sh: MultiScholaR needs the program /usr/bin/which, which this system does not have." >&2
    echo "  Install it first (Fedora, RHEL: sudo dnf install which; Arch Linux: sudo pacman -S which;" >&2
    echo "  Debian, Ubuntu: sudo apt install debianutils; openSUSE: sudo zypper install which)." >&2
    exit 1
fi

data="${XDG_DATA_HOME:-$HOME/.local/share}"
dest="$data/multischolar/$version"

# A copy that is open keeps running from files this would replace.
installed="$(readlink -f "$data/multischolar" 2>/dev/null || true)"
for exe in /proc/[0-9]*/exe; do
    case "$(readlink "$exe" 2>/dev/null || true)" in
        "${installed:-$data/multischolar}"/*/app/multischolar*)
            echo "install.sh: MultiScholaR is open. Close it, then run install.sh again." >&2
            exit 1
            ;;
    esac
done

# The libraries the window needs: without them the program ends before it can say anything.
if command -v ldd >/dev/null 2>&1; then
    missing="$(ldd "$here/app/multischolar" 2>/dev/null | awk '/not found/ {print $1}' | sort -u | tr '\n' ' ')"
    if [ -n "$missing" ]; then
        echo "install.sh: this system is missing libraries that MultiScholaR needs to open its window:" >&2
        echo "  $missing" >&2
        echo "  Install them with your system's package manager, then run install.sh again." >&2
        exit 1
    fi
fi

# Free space in the nearest folder that exists, with 100 MB to spare.
folder="$data"
while [ ! -d "$folder" ]; do folder="$(dirname "$folder")"; done
need="$(du -sk "$here/app" | awk '{print $1 + 102400}')"
free="$(df -Pk "$folder" | awk 'NR == 2 {print $4}')"
if [ -n "$free" ] && [ "$free" -lt "$need" ]; then
    echo "install.sh: MultiScholaR needs $(awk -v k="$need" 'BEGIN {printf "%.1f", k / 1048576}') GB of free space in $folder; there is $(awk -v k="$free" 'BEGIN {printf "%.1f", k / 1048576}') GB." >&2
    exit 1
fi

echo "Installing MultiScholaR $version into $dest"
icons="$data/icons/hicolor/512x512/apps"
entry="$data/applications/multischolar.desktop"
icon="$icons/multischolar.png"
trap 'rm -rf "$dest.partial" "$dest.previous" "$entry.partial" "$icon.partial"; rmdir "$data/multischolar" 2>/dev/null || true' EXIT

# Everything that needs space is written beside its final place first, so that a disk that fills up leaves nothing
# half-installed and an earlier installation as it was. One `&&` chain: `set -e` does not hold inside an `if`.
write_files() {
    rm -rf "$dest.partial" "$dest.previous" &&
    mkdir -p "$dest.partial" "$data/applications" "$icons" &&
    cp -a "$here/app" "$dest.partial/app" &&
    cp "$here/VERSION.json" "$here/THIRD-PARTY-NOTICES.txt" "$here/multischolar.png" "$dest.partial/" &&
    install -m 0755 "$here/uninstall.sh" "$dest.partial/uninstall.sh" &&
    # The launcher the menu entry starts. Electron's sandbox needs unprivileged user namespaces, which
    # Ubuntu 23.10 and later restrict through AppArmor for programs installed per user; only there is
    # the sandbox turned off (the window shows only the application's own local server, with context
    # isolation and no Node in the page).
    cat >"$dest.partial/multischolar" <<'LAUNCHER' &&
#!/bin/sh
here="$(cd "$(dirname "$(readlink -f "$0")")" && pwd -P)"
if [ "$(cat /proc/sys/kernel/apparmor_restrict_unprivileged_userns 2>/dev/null)" = "1" ]; then
    exec "$here/app/multischolar" --no-sandbox "$@"
fi
exec "$here/app/multischolar" "$@"
LAUNCHER
    chmod 0755 "$dest.partial/multischolar" &&
    cp "$here/multischolar.png" "$icon.partial" &&
    sed -e "s|@EXEC@|$dest/multischolar|g" -e "s|@VERSION@|$version|g" -e "s|@ICON@|$icon|g" \
        "$here/multischolar.desktop" >"$entry.partial" &&
    chmod 0644 "$entry.partial"
}

# Only renames from here on. The same version installed before is put back if its place cannot be taken.
put_in_place() {
    if [ -d "$dest" ]; then mv "$dest" "$dest.previous" || return 1; fi
    if mv "$dest.partial" "$dest" && mv "$icon.partial" "$icon" && mv "$entry.partial" "$entry"; then return 0; fi
    rm -rf "$dest"
    if [ -d "$dest.previous" ]; then mv "$dest.previous" "$dest"; fi
    return 1
}

if ! problem="$(write_files 2>&1 && put_in_place 2>&1)"; then
    echo "install.sh: MultiScholaR $version was not installed: its files could not be written to $data." >&2
    echo "  Check that the disk is not full and that you may write there, then run install.sh again." >&2
    echo "  The system said: $(printf '%s\n' "$problem" | head -n 1)" >&2
    exit 1
fi
rm -rf "$dest.previous"
if command -v update-desktop-database >/dev/null 2>&1; then
    update-desktop-database "$data/applications" >/dev/null 2>&1 || true
fi

echo "MultiScholaR $version is installed. Start it from the applications menu, or run:"
echo "    $dest/multischolar"
echo "To remove it: $dest/uninstall.sh"
for other in "$data"/multischolar/*/; do
    other="${other%/}"
    if [ "$other" != "$dest" ] && [ -x "$other/uninstall.sh" ]; then
        echo "Another version is still installed: ${other##*/} ($(du -sh "$other" | awk '{print $1}')). To remove it, run $other/uninstall.sh"
    fi
done

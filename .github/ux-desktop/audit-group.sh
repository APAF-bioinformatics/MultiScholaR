#!/bin/bash
# Audit probe groups on Linux. Usage: audit-group.sh <group>
set -u
here="$(cd "$(dirname "$0")" && pwd)"
go() { # MODE TAG route [env...]
  local mode="$1" tag="$2" route="$3"; shift 3
  echo "=============== $mode $tag $route"
  source "$here/display.sh" 1920 1080
  env UX_MODE="$mode" UX_TAG="$tag" "$@" timeout -k 10 2700 dbus-run-session -- node "$here/audit.js" "$route" || echo "$mode $tag $route ended with $?"
}
mount_exfat() {
  sudo apt-get install -y -qq exfatprogs "linux-modules-extra-$(uname -r)" >/dev/null 2>&1
  sudo modprobe exfat || sudo apt-get install -y -qq exfat-fuse >/dev/null 2>&1
  truncate -s 6G "$RUNNER_TEMP/disk.img"; mkfs.exfat "$RUNNER_TEMP/disk.img" >/dev/null || return 1
  sudo mkdir -p /mnt/usb; sudo mount -o "loop,uid=$(id -u),gid=$(id -g)" "$RUNNER_TEMP/disk.img" /mnt/usb || return 1
  mount | grep /mnt/usb | tee "$UX_OUT/exfat.txt"; touch /mnt/usb/a; ln /mnt/usb/a /mnt/usb/b 2>&1 | tee -a "$UX_OUT/exfat.txt"; rm -f /mnt/usb/a
}
case "$1" in
  local-a) for r in dia lfq tmt; do go route local "$r"; done ;;
  local-b) for r in limpa metab lipid trx; do go route local "$r"; done ;;
  special) go integration int integration; go route first limpa UX_SHORT=1; go reopen reopen limpa; go route first lfq UX_SHORT=1; go reopen reopen lfq ;;
  checkpoint) go checkpoint checkpoint dia ;;
  integration) go integration int integration ;;
  special-b) go route first dia UX_SHORT=1; go reopen reopen dia; go route first metab UX_SHORT=1; go reopen reopen metab; go stop stop limpa ;;
  big) for r in metab lipid trx; do s=1000; [ "$r" = lipid ] && s=300; [ "$r" = trx ] && s=60; go route big "$r" UX_SCALE=$s UX_SHORT=1; done ;;
  exfat) mount_exfat || { echo "no exfat"; exit 0; }
    for r in metab lipid trx lfq tmt dia limpa; do go route exfat "$r" UX_PROJ=/mnt/usb UX_SHORT=1 UX_MINUTES=20; done
    for r in dia metab; do go route forusb "$r" UX_SHORT=1; mkdir -p /mnt/usb/copied; rm -rf "/mnt/usb/copied/$r"; cp -r "$UX_WORK/projects/$r" "/mnt/usb/copied/$r"; go reopen copied "$r" UX_PROJ=/mnt/usb/copied UX_MINUTES=20; done ;;
esac
exit 0

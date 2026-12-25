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
  n-marks) for r in dia lfq; do go marks marks "$r" UX_MINUTES=44; done ;;
  n-omics) for r in lipid metab; do go marks marks "$r" UX_MINUTES=44; done ;;
  c-sentence) for r in trx lipid; do go sentence sentence "$r" UX_MINUTES=30; done ;;
  n-why) go saveall saveall lipid UX_MINUTES=30; go saveall saveall metab UX_MINUTES=30 ;;
  n-save) go saveall saveall lipid UX_SCALE=300 UX_MINUTES=40; go saveall saveall metab UX_SCALE=300 UX_MINUTES=40; go saveall saveall trx UX_SCALE=20 UX_MINUTES=30 ;;
  r-dia) go marks marks dia UX_MINUTES=44; go repeat repeat dia ;;
  r-omics) for r in lipid metab; do go marks marks "$r" UX_MINUTES=44; done ;;
  r-lfq) go marks marks lfq UX_MINUTES=44; go termexport termexport dia UX_MINUTES=44 ;;
  r-term) go term term limpa UX_MINUTES=44 ;;
  r-usb) mount_exfat || { echo "no exfat"; exit 0; }
    for r in lfq tmt; do go route exfat "$r" UX_PROJ=/mnt/usb UX_SHORT=1 UX_MINUTES=20; done
    for r in dia limpa; do go refused refused "$r" UX_PROJ=/mnt/usb UX_MINUTES=12; done
    go forusb forusb dia; mkdir -p /mnt/usb/copied "$RUNNER_TEMP/ro" "$RUNNER_TEMP/ro2"; cp -r "$UX_WORK/projects/dia" /mnt/usb/copied/dia; cp -r "$UX_WORK/projects/dia" "$RUNNER_TEMP/ro/dia"
    go oncopy copied dia UX_PROJ=/mnt/usb/copied UX_MINUTES=30
    chmod 555 "$RUNNER_TEMP/ro" "$RUNNER_TEMP/ro2"
    go oncopy roparent dia UX_PROJ="$RUNNER_TEMP/ro" UX_SHORT=1 UX_RO=1; go setuponly ronew lfq UX_PROJ="$RUNNER_TEMP/ro2" UX_RO=1 ;;
  r2-a) go regroup regroup lipid; go group group lipid UX_MINUTES=20; go group group metab UX_MINUTES=20 ;;
  r2-b) go sessions sessions dia UX_MINUTES=44; go group group lfq UX_MINUTES=20 ;;
  r3) mkdir -p "$RUNNER_TEMP/ro3/lfq"; chmod 555 "$RUNNER_TEMP/ro3/lfq" "$RUNNER_TEMP/ro3"; go setuponly ronew lfq UX_PROJ="$RUNNER_TEMP/ro3" UX_RO=1 UX_MINUTES=10 ;;
esac
exit 0

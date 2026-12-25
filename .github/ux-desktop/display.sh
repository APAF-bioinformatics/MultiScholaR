#!/bin/bash
# A virtual screen with a simple window manager (openbox). Usage: source display.sh WIDTH HEIGHT
pkill -x openbox 2>/dev/null; pkill -x Xvfb 2>/dev/null; sleep 1; rm -f /tmp/.X99-lock
export DISPLAY=:99
setsid Xvfb :99 -screen 0 "${1}x${2}x24" -nolisten tcp >/tmp/xvfb.log 2>&1 &
for _ in $(seq 1 50); do xdpyinfo >/dev/null 2>&1 && break; sleep 0.2; done
setsid openbox >/tmp/openbox.log 2>&1 &
sleep 1

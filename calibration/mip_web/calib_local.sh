#!/bin/bash
# WSL launcher for Hodoscope calibration review (ADC and T0): ~/calib.sh [RUN] [--kaon] [--dc-tdc].
set -euo pipefail
# Follow the normal ssh kek configuration unless a node is explicitly requested.
calib_node="${CALIB_NODE:-}"
calib_ssh_opts=()
if [ -n "$calib_node" ]; then
  if [[ ! "$calib_node" =~ ^[A-Za-z0-9][A-Za-z0-9.-]*$ ]]; then
    echo 'CALIB_NODE must be a hostname' >&2
    exit 1
  fi
  calib_ssh_opts=(-o "HostName=${calib_node}")
fi
run=""
particle_arg=""
mode_arg=""
if [ "$#" -gt 0 ] && [[ "$1" =~ ^[0-9]{1,5}$ ]]; then
  run="$1"
  shift
fi
while [ "$#" -gt 0 ]; do
  case "$1" in
    --kaon) particle_arg="--kaon" ;;
    --dc-tdc) mode_arg="--mode dc_tdc" ;;
    *) echo 'Usage: calib.sh [RUN] [--kaon] [--dc-tdc]' >&2; exit 1 ;;
  esac
  shift
done
port="${CALIB_PORT:-${MIP_PORT:-8767}}"
if [[ ! "$port" =~ ^[0-9]{4,5}$ ]] || [ "$port" -lt 1024 ] || [ "$port" -gt 65535 ]; then
  echo 'CALIB_PORT must be a port number (1024–65535)' >&2
  exit 1
fi
url="http://localhost:${port}/"
if [ -n "$run" ]; then url="${url}?run=${run}"; fi
if [ -n "$particle_arg" ]; then
  if [ -n "$run" ]; then url="${url}&particle=K"; else url="${url}?particle=K"; fi
fi
if [ -n "$mode_arg" ]; then
  if [[ "$url" == *"?"* ]]; then url="${url}&mode=dc_tdc"; else url="${url}?mode=dc_tdc"; fi
fi
ssh -x -t "${calib_ssh_opts[@]}" -o ExitOnForwardFailure=yes -L "${port}:localhost:${port}" kek \
  "/home/had/sryuta/JPARC2025E72/calibration/mip_web/mip_remote.sh ${run} ${particle_arg} ${mode_arg} --port ${port}" |
while IFS= read -r line; do
  printf '%s\n' "$line"
  case "$line" in
    *"open http"*)
      if command -v explorer.exe >/dev/null 2>&1; then
        explorer.exe "$url" >/dev/null 2>&1 || true
      else
        echo "Browser: $url"
      fi ;;
  esac
done

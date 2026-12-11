#!/bin/bash
# ws.sh 'remote command' : ssh to the workstation, retrying when the connection is reset at key exchange
for i in 1 2 3 4 5 6 7 8; do
  out=$(ssh -o BatchMode=yes -o ConnectTimeout=15 "${WS_HOST:?set WS_HOST to user@workstation}" "$1" 2>&1); rc=$?
  if [ $rc -eq 255 ] && echo "$out" | grep -q "kex_exchange_identification\|Connection reset\|Connection closed"; then sleep 5; continue; fi
  echo "$out"; exit $rc
done
echo "ws.sh: gave up"; exit 255

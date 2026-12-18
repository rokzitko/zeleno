#!/bin/sh
set -eu
# Run from playground/. One self-contained ES module also works on hosts
# that don't supply a MIME type for .wasm.
"${EMXX:-em++}" -std=c++20 -I../include wasm/bridge.cpp -O3 -flto \
  -fexceptions -sALLOW_MEMORY_GROWTH -sSTACK_SIZE=1048576 \
  -sENVIRONMENT=web,worker -sEXPORT_ES6 -sMODULARIZE -sSINGLE_FILE \
  -sEXPORTED_FUNCTIONS=_free -sEXPORTED_RUNTIME_METHODS=UTF8ToString,stringToNewUTF8 \
  --no-entry -o wasm/engine.mjs

#!/bin/bash
cd "$(dirname "$0")"
for sd in 3 4; do python3 conv_v6.py $sd 0.5 dt & python3 conv_v6.py $sd 1.0; wait; python3 conv_v6.py $sd 0.25; done; echo CONV DONE

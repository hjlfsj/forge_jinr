#!/bin/bash
# crush

./build/bin/crush/crush_t0s_trace $1
./build/bin/crush/crush_trigger  $1
./build/bin/crush/crush_t0d2 $1
./build/bin/coke -x $1 
./build/bin/smelt -r $1 -t main  t0d2 t0gagg_trace

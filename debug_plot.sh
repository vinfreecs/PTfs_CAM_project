#!/bin/bash

module load intel likwid
make EXTRA_FLAGS=-DDEBUG

echo "Debug test code "

./test

./plot.sh
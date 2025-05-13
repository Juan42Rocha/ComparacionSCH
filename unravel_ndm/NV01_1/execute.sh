#!/bin/bash

export OMP_NUM_THREADS=22
/usr/bin/time ./main >> info.txt 2>&1  


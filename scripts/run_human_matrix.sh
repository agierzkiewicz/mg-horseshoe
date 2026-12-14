#!/bin/bash

REPO="$(cd "$(dirname "$0")/.." && pwd)"
SCRIPT_DIR="$REPO/scripts"

./human_check_matrix X
./human_check_matrix A1
./human_check_matrix A2
./human_check_matrix A3
./human_check_matrix A4
./human_check_matrix A5
./human_check_matrix A6
./human_check_matrix B1
./human_check_matrix B2
./human_check_matrix B3
./human_check_matrix B4
./human_check_matrix B5
./human_check_matrix B6
./human_check_matrix B7
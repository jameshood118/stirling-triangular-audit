#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
# Extract the original certificate and the recorded modular tables.
mkdir -p proof_candidate
unzip -o -q atlas_eisold_66066_proof_candidate.zip -d proof_candidate
unzip -p proof_candidate/prior_certificates/atlas_eisold_bounded_lattice_sieve.zip modular_tables.txt > modular_tables.txt
python verify_descent_independent.py
python proof_candidate/verify_exact_data.py
python verify_log_independent.py proof_candidate
python verify_group_orders.py modular_tables.txt
python verify_jacobian_tables.py modular_tables.txt
python verify_rational_jacobian.py
python verify_height_constant.py
python verify_height_64.py
python verify_height_pairing.py
g++ -std=c++17 -O3 verify_finite_box.cpp -o verify_finite_box
./verify_finite_box modular_tables.txt 300 | tee finite_box_audit.log
python verify_box_survivors.py
# Separately execute magma_basis_recheck.m in Magma, without assuming GRH.

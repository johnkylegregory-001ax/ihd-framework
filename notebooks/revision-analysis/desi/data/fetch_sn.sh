#!/usr/bin/env bash
# Fetch the public supernova distance data used by run_de_fit.py (about 95 MB, not kept in git).
# Source: https://github.com/CobayaSampler/sn_data
set -euo pipefail
base=https://raw.githubusercontent.com/CobayaSampler/sn_data/master
dest="$(dirname "$0")/sn"
for f in PantheonPlus/Pantheon+SH0ES.dat PantheonPlus/Pantheon+SH0ES_STAT+SYS.cov \
         DESY5/DES-SN5YR_HD.csv DESY5/covsys_000.txt \
         DES-Dovekie/DES-Dovekie_HD.csv DES-Dovekie/covtot_inv_000.npz \
         Union3/lcparam_full.txt Union3/mag_covmat.txt; do
  mkdir -p "$dest/$(dirname "$f")"
  [ -s "$dest/$f" ] || curl -sSfL --retry 3 -o "$dest/$f" "$base/${f//+/%2B}"
done
(cd "$dest" && sha256sum -c ../sn.sha256)

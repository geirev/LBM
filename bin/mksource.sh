#!/usr/bin/env bash
# Emit Makefile source lists, preserving existing variable names.
set -euo pipefail
shopt -s nullglob
emit_list() {
    local variable=$1; shift
    local -a files=("$@")
    ((${#files[@]})) || return 0
    mapfile -t files < <(printf '%s\n' "${files[@]}" | LC_ALL=C sort -u)
    printf '%s = \\\n' "$variable"
    local i
    for ((i=0; i<${#files[@]}; i++)); do
        if ((i+1 < ${#files[@]})); then printf '\t%s \\\n' "${files[i]}";
        else printf '\t%s\n\n' "${files[i]}"; fi
    done
}
emit_list F90SOURCE *.F90 *.f90
emit_list F77SOURCE *.F *.f
emit_list INCSOURCE *.H

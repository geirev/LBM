# Read case descriptions and integer parameter assignments from mod_dimensions.F90.
function trim(s) { gsub(/^[[:space:]]+|[[:space:]]+$/, "", s); return s }
function emit(  nyg) {
    if (num == "") return
    nyg = (ny != "" && tiles != "") ? ny * tiles : "?"
    printf "%4s  %-57.57s %6s %6s %6s %7s %7s %8s\n", num, desc, nx, ny, nz, tiles, nyg, tracer
}
BEGIN {
    printf "%4s  %-57s %6s %6s %6s %7s %7s %8s\n", "CASE", "Description", "nx", "ny", "nz", "ntiles", "nyg", "ntracer"
    print "--------------------------------------------------------------------------------------------------------------------"
    num = ""
}
/^[[:space:]]*#(if|elif)[[:space:]]+CASE[[:space:]]*==[[:space:]]*[0-9]+/ {
    emit()
    split($0, parts, /[[:space:]]+/)
    num = $0
    sub(/^.*CASE[[:space:]]*==[[:space:]]*/, "", num)
    sub(/[^0-9].*$/, "", num)
    desc = ""; nx = ny = nz = tiles = tracer = "?"
    next
}
num != "" && /^[[:space:]]*#(else|endif)/ { emit(); num = ""; next }
num != "" && desc == "" && /^[[:space:]]*!/ {
    desc = trim($0); sub(/^![[:space:]]*/, "", desc)
    if (num == 12 && desc !~ /DEFAULT|default/) desc = desc " (default)"
    next
}
num != "" && /integer[[:space:]]*,[[:space:]]*parameter[[:space:]]*::/ {
    line = $0
    sub(/!.*/, "", line)
    sub(/^.*::/, "", line)
    n = split(line, assignments, ",")
    for (i=1; i<=n; i++) {
        split(assignments[i], pair, "=")
        key=trim(pair[1]); val=trim(pair[2])
        if (key == "nx") nx=val
        else if (key == "ny") ny=val
        else if (key == "nz") nz=val
        else if (key == "ntiles") tiles=val
        else if (key == "ntracer") tracer=val
    }
}
END { emit() }

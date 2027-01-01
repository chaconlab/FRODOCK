# Normalise the two things in FRODOCK's program transcripts that cannot be the
# same twice, so that output hashes compare across runs and across machines.
# Everything else passes through byte for byte, including every score, radius,
# point count and correlation value the tools print.
#
#   -v kind=log    mask elapsed-time strings and absolute paths
#   -v kind=raw    pass through (default)
#
# Only the transcripts are normalised.  No produced file (.mrc map, dock.dat,
# clust_dock.dat, pose PDB, <pdb>_ASA.pdb) is touched: those were confirmed
# byte-identical across repeated runs, so they are hashed verbatim and any
# change in a number in them fails the gate.
#
# What is masked, and why nothing else is
# ---------------------------------------
# 1. Elapsed time.  src/libtools/include/timer.h renders a timer as
#    " %Hh. %M' %S''" (and src/libsas/include/timer.h as " %H Hours %M Minutes
#    %S Seconds"), and frodock prints two of them:
#
#        frodock>  Precomputation of Ligand spherical representationfrodock>  Time:  00h. 00' 03''
#        frodock> Total time:  00h. 00' 01''
#
#    Both are wall-clock by construction.  The mask is the whole time string, so
#    the label around it ("Total time:") is still hashed and a run that changes
#    *which* timers it reports still shows up.
#
# 2. Absolute paths.  frodock echoes the SOAP potential it was given:
#
#        frodock> Reading /home/user/frodock/bin/soap.bin Points 150
#        frodock> Reading SOAP-potential file: /home/user/frodock/bin/soap.bin
#
#    The path is where the checkout happens to live, so hashing it would fail
#    every `-b` run and every clone in another directory while nothing about the
#    docking had changed.  The rest of those lines, including "Points 150", is
#    still hashed.  Relative paths are not masked: `frodockonstraints` prints its
#    constraint file as given, and that is a test input, not a machine detail.
#
# Both masks are fixed tokens ("<elapsed>", "<path>"), not width-preserving
# fills, because the digit count of an elapsed time genuinely does change.

# Replace every whitespace-delimited token that starts with '/' at a token
# boundary.  Written as a scan rather than a gsub so the surrounding spacing is
# reproduced exactly and only the path itself disappears.
function mask_paths(s,   out, n, i, c) {
    out = ""; n = length(s); i = 1
    while (i <= n) {
        c = substr(s, i, 1)
        if (c == "/" && (i == 1 || substr(s, i - 1, 1) == " " || substr(s, i - 1, 1) == "\t")) {
            out = out "<path>"
            while (i <= n && substr(s, i, 1) != " " && substr(s, i, 1) != "\t") i++
        } else {
            out = out c; i++
        }
    }
    return out
}

kind == "log" {
    line = $0
    gsub(/[0-9]+h\. [0-9]+' [0-9]+''/, "<elapsed>", line)
    gsub(/[0-9]+ Hours [0-9]+ Minutes [0-9]+ Seconds/, "<elapsed>", line)
    print mask_paths(line)
    next
}

{ print }

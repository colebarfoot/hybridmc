# corr.awk: mean, error and effective mass of the time-slice correlator
# reads a PREFIX_G.dat file; prints  t  G  dG  meff  dmeff
#
#   -v tmin=T   skip measurements before trajectory T (thermalisation)
#   -v bin=B    rows per bin for errors (default 10)
#
# errors: binned standard error for G, binned jackknife for meff

function acosh(x) { return log(x + sqrt(x*x - 1)) }

function meff(g, t) {
    r = (g[t-1] + g[t+1]) / (2*g[t])
    return (r > 1) ? acosh(r) : "nan"
}

BEGIN { if (bin == "") bin = 10; if (tmin == "") tmin = 0 }

/^#/ { next }
$1 < tmin { next }

{
    L = NF - 1
    k++
    for (i = 0; i < L; i++) acc[i] += $(i+2)
    if (k == bin) {
        nb++
        for (i = 0; i < L; i++) { b[nb, i] = acc[i] / bin; tot[i] += b[nb, i]; acc[i] = 0 }
        k = 0
    }
}

END {
    if (nb < 2) { print "corr.awk: not enough bins" > "/dev/stderr"; exit 1 }

    for (i = 0; i < L; i++) gm[i] = tot[i] / nb
    for (i = 0; i < L; i++) {
        v = 0
        for (j = 1; j <= nb; j++) v += (b[j, i] - gm[i])^2
        ge[i] = sqrt(v / (nb * (nb - 1)))
    }

    # jackknife effective mass, t = 1 .. L/2 - 1
    for (t = 1; t < L/2; t++) {
        m0[t] = meff(gm, t)
        s = 0; s2 = 0; ok = 1
        for (j = 1; j <= nb; j++) {
            for (i = t-1; i <= t+1; i++) gj[i] = (tot[i] - b[j, i]) / (nb - 1)
            mj = meff(gj, t)
            if (mj == "nan") { ok = 0; break }
            mjk[j] = mj; s += mj
        }
        if (!ok) { me[t] = "nan"; continue }
        s /= nb
        for (j = 1; j <= nb; j++) s2 += (mjk[j] - s)^2
        me[t] = sqrt((nb - 1) / nb * s2)
    }

    for (t = 0; t <= L/2; t++) {
        if (t >= 1 && t < L/2) printf "%d %.8g %.4g %s %s\n", t, gm[t], ge[t], m0[t], me[t]
        else                   printf "%d %.8g %.4g nan nan\n", t, gm[t], ge[t]
    }
}

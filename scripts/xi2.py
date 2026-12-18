#!/usr/bin/env python3
"""Second-moment correlation length from a run's chi and F columns.

usage: python3 scripts/xi2.py DATAFILE NSIDE [BINSIZE]

Errors: chi from binned standard error, xi2 from a binned jackknife.
Choose BINSIZE well above tau_int (default 100).
"""

import math
import sys

def load(path):
    with open(path) as f:
        header = f.readline().lstrip('#').split()
        rows = [list(map(float, line.split())) for line in f if line.strip()]
    col = {name: i for i, name in enumerate(header)}
    for name in ('chi', 'F'):
        if name not in col:
            sys.exit(f"{path}: no '{name}' column (add 'observe {name}')")
    return [r[col['chi']] for r in rows], [r[col['F']] for r in rows]



def xi2(chi, F, L):
    r = chi / F - 1.0
    return math.sqrt(r) / (2.0 * math.sin(math.pi / L)) if r > 0 else float('nan')


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    path, L = sys.argv[1], int(sys.argv[2])
    B = int(sys.argv[3]) if len(sys.argv) > 3 else 100

    chi, F = load(path)
    nb = len(chi) // B
    if nb < 2:
        sys.exit("not enough data for that bin size")

    bc = [sum(chi[b*B:(b+1)*B]) / B for b in range(nb)]
    bF = [sum(F[b*B:(b+1)*B]) / B for b in range(nb)]
    sc, sF = sum(bc), sum(bF)

    chi_m = sc / nb
    chi_e = math.sqrt(sum((x - chi_m)**2 for x in bc) / (nb * (nb - 1)))

    full = xi2(sc / nb, sF / nb, L)
    jk = [xi2((sc - bc[b]) / (nb - 1), (sF - bF[b]) / (nb - 1), L)
          for b in range(nb)]
    mj = sum(jk) / nb
    xi_e = math.sqrt((nb - 1) / nb * sum((x - mj)**2 for x in jk))

    print(f"bins: {nb} x {B}")
    print(f"chi = {chi_m:.6g} ± {chi_e:.2g}")
    print(f"xi2 = {full:.6g} ± {xi_e:.2g}")


if __name__ == '__main__':
    main()

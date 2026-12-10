# _iso_power_char0.py -- CHARACTERISTIC-0 lift of R-D5-TAIL fact M2.
#
# M2 (mod p, established by _iso_power.py):  (v*^T A v*)^2  in  <J>  while
# v*^T A v* is NOT in <J>, for the survivor family b3 = y1^2*(c2 y1 + c0 y2 +
# c1 y3), v* = (0, c1, -c0), A = Hess3 a5, J = <coeff_y E0..E3>.
#
# This script attempts the same membership as an EXACT statement over the
# rational function field Q(c0,c1,c2): it keeps c0,c1,c2 as ground-field
# parameters (ring characteristic 0) instead of specializing them to integers
# mod p. If  reduce(iso^2, std(J)) == 0  over Q(c0,c1,c2), then M2 holds over
# characteristic 0 -- not merely at finitely many primes/points -- and the
# [machine-modular] label on R-D5-TAIL can be upgraded to a char-0 result.
#
# To avoid trusting Singular's std, when the reduction is 0 the script also
# extracts an explicit cofactor certificate via  lift(J, iso^2)  and
# re-verifies the polynomial identity  sum g_i * J_i == iso^2  EXACTLY in
# sympy over Q(c0,c1,c2). This mirrors the Nullstellensatz-witness method that
# certified R-D5-GEN.
#
# FAIL-CLOSED: a std/lift over Q(c) may exceed this environment's compute
# ceiling (long WSL jobs die near 10 min). On timeout or parse failure the
# script exits NONZERO and prints COMPUTE-BOUND so the result is never silently
# claimed. A char-0 theorem is asserted ONLY on an exact sympy re-verification.
#
#   py -u _iso_power_char0.py
import os, re, subprocess, sys
import sympy as sp
import _d5_close as base
from _d5_close import Y, a5, E_components, coeffs_in_y, AV, s_poly

y1, y2, y3 = Y
c0, c1, c2 = sp.symbols('c0 c1 c2')
ND = os.path.join(os.path.dirname(os.path.abspath(__file__)), '_lean', 'survtgt')
os.makedirs(ND, exist_ok=True)
TMO = 480  # seconds inside WSL; fail-closed past this


def run(text, tmo=TMO):
    fn = os.path.join(ND, 'pw_char0.sing')
    with open(fn, 'w', newline='\n') as f:
        f.write(text)
    w = '/mnt/c/' + os.path.abspath(fn)[3:].replace('\\', '/')
    r = subprocess.run(base.WSL + ['bash', '-c', f'timeout {tmo} Singular -q < "{w}"'],
                       capture_output=True, text=True)
    return r.stdout, r.stderr, r.returncode


def build():
    b3 = c2 * y1**3 + c0 * y1**2 * y2 + c1 * y1**2 * y3
    (E3, E2, E1, E0), A = E_components(a5, b3)
    J = []
    for e in (E3, E2, E1, E0):
        J += [q for q in coeffs_in_y(sp.expand(e)) if q != 0]
    vs = sp.Matrix([0, c1, -c0])
    iso = sp.expand((vs.T * A * vs)[0])
    return J, iso, A


def main():
    print('=== M2 char-0 attempt: (v*^T A v*)^2 in <J> over Q(c0,c1,c2) ===')
    J, iso, A = build()
    print(f'  |J| generators = {len(J)};  iso deg_y = {sp.Poly(iso, *Y).total_degree() if iso!=0 else 0}')

    # Phase 1: decisive reduce over Q(c).
    txt = [f'ring R=(0,c0,c1,c2),({AV},y1,y2,y3),dp;',
           'ideal J=' + ',\n'.join(s_poly(g) for g in J) + ';',
           'ideal S=std(J);',
           f'poly iso={s_poly(iso)};',
           'poly r1=reduce(iso,S);   "NZ1", (r1!=0);',
           'poly r2=reduce(iso^2,S); "NZ2", (r2!=0);',
           'quit;']
    out, err, rc = run('\n'.join(txt) + '\n')
    m1 = re.search(r'NZ1\s+(\d+)', out)
    m2 = re.search(r'NZ2\s+(\d+)', out)
    if rc == 124 or not (m1 and m2):
        print(f'  COMPUTE-BOUND: std/reduce over Q(c) did not finish (rc={rc}).')
        print(f'  stdout tail: {out[-200:].strip()!r}')
        print(f'  stderr tail: {err[-200:].strip()!r}')
        print('RESULT: M2 char-0 lift NOT established here -> remains [machine-modular], cloud/Singular.')
        sys.exit(2)
    nz1, nz2 = int(m1.group(1)), int(m2.group(1))
    print(f'  over Q(c): iso in <J>? {"no" if nz1 else "yes"};  iso^2 in <J>? {"YES" if nz2==0 else "NO"}')
    if nz2 != 0:
        print('RESULT: iso^2 NOT in <J> over Q(c) -- char-0 membership FAILS (modular was a false positive!).')
        sys.exit(1)
    if nz1 == 0:
        print('  NOTE: iso itself already in <J> over Q(c) (square not needed).')

    print('  reduce(iso^2, std(J)) == 0 over Q(c): char-0 membership holds by Singular std.')
    print('  Extracting explicit cofactor certificate for independent sympy re-verification...')

    # Phase 2: lift certificate, written as text, re-verified exactly in sympy.
    cert = os.path.join(ND, 'iso2_cert.txt')
    w_cert = '/mnt/c/' + os.path.abspath(cert)[3:].replace('\\', '/')
    txt2 = [f'ring R=(0,c0,c1,c2),({AV},y1,y2,y3),dp;',
            'ideal J=' + ',\n'.join(s_poly(g) for g in J) + ';',
            f'poly iso={s_poly(iso)};',
            'matrix T=lift(J,iso^2);',
            f'link L="ssi:w {w_cert}"; ' if False else '',
            f'write(":w {w_cert}", "NCOLS", nrows(T));',
            'int i; for(i=1;i<=nrows(T);i=i+1){ write(":a '
            + w_cert + '", string(T[i,1])); }',
            'quit;']
    out2, err2, rc2 = run('\n'.join([t for t in txt2 if t]) + '\n')
    if rc2 == 124 or not os.path.exists(cert):
        print(f'  lift did not finish (rc={rc2}); reduce==0 still stands as a Singular-std char-0 result,')
        print('  but the independent sympy witness was not produced.')
        print(f'  stderr tail: {err2[-200:].strip()!r}')
        sys.exit(3)

    with open(cert) as f:
        lines = [ln.strip() for ln in f if ln.strip()]
    assert lines and lines[0] == 'NCOLS', f'unexpected cert header: {lines[:1]}'
    ncols = int(lines[1])
    gstr = lines[2:2 + ncols]
    print(f'  cofactors returned: {len(gstr)} (expected {len(J)})')

    def parse(s):
        return sp.sympify(s.replace('^', '**'))
    acc = sp.Integer(0)
    for g, Ji in zip(gstr, J):
        acc += parse(g) * Ji
    diff = sp.expand(acc - iso**2)
    ok = diff == 0
    print(f'  sympy exact re-verification  sum g_i*J_i == iso^2 : {"PASS" if ok else "FAIL"}')
    if not ok:
        print(f'  residual (should be 0): {diff if len(str(diff))<200 else str(diff)[:200]+"..."}')
        sys.exit(1)
    print()
    print('CHAR-0 RESULT ESTABLISHED: (v*^T A v*)^2 in <J> over Q(c0,c1,c2), with an')
    print('explicit cofactor certificate re-verified exactly in sympy. Hence D^2_{v*} a5')
    print('vanishes on V(J) over characteristic 0: M2 holds in char 0, upgrading the')
    print('R-D5-TAIL emptiness from [machine-modular] to char-0 (modulo the sp.solve')
    print('stratification completeness caveat, which is separate).')
    sys.exit(0)


if __name__ == '__main__':
    main()

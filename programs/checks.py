#!/usr/bin/env python3
"""Exact checks of the algebra in the paper
"The quantum mixmaster universe has exactly one evolution with a scalar field as clock".
Python 3.9 or newer, standard library only, exact rational arithmetic, a few seconds.
Laurent polynomials are dictionaries {monomial: Fraction}. A derivation is given by its values on the variables, so the equations
of motion become polynomial identities. Polynomial inequalities on boxes are proved by Bernstein coefficients: a polynomial whose
Bernstein coefficients on a box are all <= c is <= c on the box.
Controls are wrong versions or models without uniqueness; the program must reject each of them.
Not checked here: the choice of constants, limits, the calculus of operators. They are treated in the paper."""
from fractions import Fraction as Q
from math import comb
import itertools, sys

class P:
    def __init__(s, d=None): s.d = {k: v for k, v in (d or {}).items() if v}
    @staticmethod
    def of(x): return x if isinstance(x, P) else P({(): Q(x)})
    def __add__(s, o):
        d = dict(s.d)
        for k, v in P.of(o).d.items(): d[k] = d.get(k, 0) + v
        return P(d)
    __radd__ = __add__
    def __neg__(s): return P({k: -v for k, v in s.d.items()})
    def __sub__(s, o): return s + (-P.of(o))
    def __rsub__(s, o): return P.of(o) - s
    def __mul__(s, o):
        d = {}
        for k, v in s.d.items():
            for l, w in P.of(o).d.items():
                e = dict(k)
                for x, n in l: e[x] = e.get(x, 0) + n
                m = tuple(sorted((x, n) for x, n in e.items() if n))
                d[m] = d.get(m, 0) + v * w
        return P(d)
    __rmul__ = __mul__
    def __truediv__(s, c): return s * (1 / Q(c))
    def __pow__(s, n):
        if n < 0:
            (k, v), = s.d.items(); return P({tuple((x, -e) for x, e in k): 1 / v}) ** (-n)
        r = P.of(1)
        for _ in range(n): r = r * s
        return r
    def zero(s): return not s.d
    def sub(s, x, val):
        """replace the variable x (nonnegative powers) by a polynomial"""
        r = P()
        for k, v in s.d.items():
            e = dict(k); n = e.pop(x, 0)
            r = r + P({tuple(sorted(e.items())): v}) * P.of(val) ** n
        return r

def var(names): return [P({((x, 1),): Q(1)}) for x in names.split()]
def der(p, rule):
    """derivation with the given values on variables; variables that are not listed are constants"""
    r = P()
    for k, v in p.d.items():
        for i, (x, n) in enumerate(k):
            if x in rule:
                rest = P({k[:i] + (((x, n - 1),) if n != 1 else ()) + k[i + 1:]: v * n})
                r = r + rest * rule[x]
    return r
def bernstein_max(p, box):
    """largest Bernstein coefficient of p on the box {x: (lo, hi)}: an upper bound for p there"""
    p = P.of(p); names = list(box)
    for x in names:
        lo, hi = map(Q, box[x]); p = p.sub(x, P.of(lo) + (hi - lo) * var(x)[0])
    deg = [max([dict(k).get(x, 0) for k in p.d] + [0]) for x in names]
    co = {}
    for k, v in p.d.items():
        e = dict(k); assert set(e) <= set(names); co[tuple(e.get(x, 0) for x in names)] = v
    best = None
    for idx in itertools.product(*(range(n + 1) for n in deg)):
        s = Q(0)
        for e, v in co.items():
            t = v
            for i, j, n in zip(idx, e, deg): t = t * Q(comb(i, j), comb(n, j)) if j <= i else 0
            s += t
        best = s if best is None else max(best, s)
    return best

bad = []
def check(name, ok):
    print(("ok        " if ok else "FAILED    ") + name)
    if not ok: bad.append(name)
def control(name, accepted):
    print(("rejected  " if not accepted else "FAILED    ") + "control: " + name)
    if accepted: bad.append(name)
def le(p, box, c=0): return bernstein_max(p, box) <= c
def lt(p, box): return bernstein_max(p, box) < 0

# 1. The potential. B = e^{b/2}, D = e^{d/2}; on the sector l_1 = b the others are l_2 = -b/2+d/2, l_3 = -b/2-d/2.
B, D = var('B D')
L = [B ** 2, B ** -1 * D, B ** -1 * D ** -1]                         # e^{l_i}
def pot(n):                                                          # W for the structure constants n
    w = P()
    for i in range(3):
        j, k = (i + 1) % 3, (i + 2) % 3
        w = w + n[i] ** 2 * L[i] ** -8 - 2 * n[j] * n[k] * L[i] ** 4
    return w
ch = lambda j: (D ** (2 * j) + D ** (-2 * j)) / 2                    # cosh(j d)
db = lambda p: der(p, {'B': B / 2})                                  # d/db
W = pot((1, 1, 1)); e2b, e8b = B ** -4, B ** -16                     # e^{-2b}, e^{-8b}
W1, W2 = 2 * B ** 8 * (ch(4) - 1), 4 * e2b * (ch(2) - 1)
check("W = W_1-W_2-4e^{-2b}+e^{-8b} on a sector", (W - (W1 - W2 - 4 * e2b + e8b)).zero())
GD = db(W)
check("G = 4W+6W_2+24e^{-2b}-12e^{-8b} on D", (GD - (4 * W + 6 * W2 + 24 * e2b - 12 * e8b)).zero())
check("G = 4(W_1-W_2)+6W_2+8e^{-2b}-8e^{-8b} on D", (GD - (4 * (W1 - W2) + 6 * W2 + 8 * e2b - 8 * e8b)).zero())
check("cosh4d-1-4(cosh2d-1) = 2(cosh2d-1)^2, so W_1 >= 2W_2 for b >= 0", (ch(4) - 1 - 4 * (ch(2) - 1) - 2 * (ch(2) - 1) ** 2).zero())
def in_a(n):                                                         # square form of W with a_i^2 = e^{-2 l_i}
    a = [x ** -2 for x in L]
    return (a[0] ** 2 - n[0] * n[1] * a[1] ** 2 - n[0] * n[2] * a[2] ** 2) ** 2 - 4 * n[1] * n[2] * a[1] ** 2 * a[2] ** 2
check("W is a square minus 4 n_2 n_3 (a_2 a_3)^2 for types VIII and IX", all((pot(n) - in_a(n)).zero() for n in ((1, 1, 1), (1, 1, -1), (1, -1, 1), (-1, 1, 1))))
# gradient of W, with e_i.e_j = -1/2, against G = 12 sum (1/3-p_i) g(l_i)
g = var('g1 g2 g3'); p = var('p1 p2 p3')
dot = lambda i, j: Q(1) if i == j else Q(-1, 2)
lhs = sum((-8 * g[i] * p[j] * dot(i, j) for i in range(3) for j in range(3)), P())
rhs = sum((12 * (Q(1, 3) - p[i]) * g[i] for i in range(3)), P())
one = 1 - p[0] - p[1]
check("Y.grad W = 12 sum (1/3-p_i) g(l_i) for p_1+p_2+p_3 = 1", (lhs - rhs).sub('p3', one).zero())
gl = [x ** -8 + x ** 4 for x in L]
val = lambda w: sum((12 * (Q(1, 3) - w[i]) * gl[i] for i in range(3)), P())
check("value of G at p = (1,0,0) is dW/db", (val((1, 0, 0)) - GD).zero())
# second corner: l_3 = -s, l_{1,2} = s/2 +- e/2, T = e^{s/2}, X = e^{e/2}
T, X = var('T X'); M3 = [T * X, T * X ** -1, T ** -2]
v2 = 4 * (M3[2] ** -8 + M3[2] ** 4) - 2 * (M3[0] ** -8 + M3[0] ** 4 + M3[1] ** -8 + M3[1] ** 4)
cx = lambda j: (X ** (2 * j) + X ** (-2 * j)) / 2
check("value of G at p = (1/2,1/2,0)", (v2 - (4 * T ** 16 + 4 * T ** -8 - 4 * T ** -8 * cx(4) - 4 * T ** 4 * cx(2))).zero())
end = lambda q, n: sum((v * T ** (dict(k).get('T', 0) + n * dict(k).get('X', 0)) for k, v in q.d.items()), P())   # X = T^n
check("  at e = 0 it is 4e^{8s}-4e^{2s}, at e = 3s it is 2e^{-4s}-2e^{-16s}",
      (end(v2, 0) - 4 * T ** 16 + 4 * T ** 4).zero() and (end(v2, 3) - 2 * T ** -8 + 2 * T ** -32).zero())
W8 = pot((-1, 1, 1)); G8 = db(W8)                                    # n_1 = -1 for the small scale factor of the channel
at0 = lambda q: sum((P({tuple((x, e) for x, e in k if x != 'D'): v}) for k, v in q.d.items()), P())      # d = 0
check("type VIII, axis of the channel: W = 4e^{-2b}+e^{-8b}, G = -8e^{-2b}-8e^{-8b}",
      (at0(W8) - 4 * e2b - e8b).zero() and (at0(G8) + 8 * e2b + 8 * e8b).zero())
nonneg = lambda q: all(v >= 0 for v in q.d.values())
check("type IX, axis of the channel: G = 8e^{-2b}(1-e^{-6b}) >= 0", (at0(GD) - 8 * e2b + 8 * e8b).zero())
control("type VIII has G >= 0 on the axis of the channel", nonneg(at0(G8)))

# 2. Equations of motion. a = p_alpha, t = tau, u = U_1, s = p~, M, Mo = dM/dalpha, N2 = N^2 = 1+a^2+t
a, t, u, s, M, Mo, Gm, hs, pt, ph = var('a t u s M Mo Gm hs pt ph')  # Gm = e^{4 alpha}G, hs = p.Hess m.p, pt = p_tau, ph = |p_beta|
N2 = 1 + a ** 2 + t
flow = {'a': 4 * (u - t) + Mo, 't': t * (8 * a + 4 * s), 'pt': Gm - 2 * hs}
dN2 = der(N2, flow)
check("(N^2)' = 8aU_1+2aM'+4tp~", (dN2 - (8 * a * u + 2 * a * Mo + 4 * t * s)).zero())
# xi = a/N: (xi^2)' N^4 = (a^2)'N^2-a^2(N^2)' must equal 2 xi xi' N^4 with the formula of the paper
def xi_ok(four): return (der(a ** 2, flow) * N2 - a ** 2 * dN2 - (2 * a * ((1 + t) * (4 * u + Mo) - four * t * N2) - 4 * a ** 2 * t * s)).zero()
check("formula for xi'", xi_ok(4))
control("formula for xi' with 2 tau instead of 4 tau", xi_ok(2))
QQ = 1 + a ** 2 + 10 * t
fall = lambda q, k: (der(1 + a ** 2 + k * t, flow) - (8 * a * u + 2 * a * Mo + t * ((8 * k - 8) * a + 4 * k * s))).zero()
check("falling: Q' = 8aU_1+2aM'+t(72a+40p~)", fall(QQ, 10) and (der(QQ, flow) - (8 * a * u + 2 * a * Mo + t * (72 * a + 40 * s))).zero())
# completion of the square, at all points: with -H = ph^2+u+M-a^2-t and N as a variable, A = |a|
A, N = var('A N')
lhs = 72 * t * A - 40 * t * ph + 20 * t * N ** -1 * (ph ** 2 - N ** 2)
check("falling: 72tA-40tp+(20t/N)(p^2-N^2) = t(72A-40N)+(20t/N)(p-N)^2", (lhs - t * (72 * A - 40 * N) - 20 * t * N ** -1 * (ph - N) ** 2).zero())
check("  and 72*(7/10)-40 > 0", 72 * Q(7, 10) - 40 > 0)
r, th, x, y, z, k, K0 = var('r th x y z k K0')
check("falling, r <= 1/2: -(2/25)(36-20r)+th*t*(2r-4r^2) < -1.8 (the maximum of 2r-4r^2 is 1/4)",
      (Q(1, 4) - (2 * r - 4 * r ** 2) - (2 * r - Q(1, 2)) ** 2).zero() and -Q(2, 25) * 26 + Q(1, 4) < -Q(18, 10))
check("falling, 17/10 <= r: 2r-3.6-0.63(4r^2-2r) and -0.63(4r^2-2r) are < -1.7 at r = 1.7 and decreasing",
      max(2 * Q(17, 10) - Q(18, 5), 0) - Q(63, 100) * (4 * Q(289, 100) - Q(17, 5)) < -Q(17, 10) and 2 - Q(63, 100) * (8 * Q(17, 10) - 2) < 0)
check("falling: 7/79 = (7/16)/(1+63/16) >= 0.08 and (3/5) > 1/1.7", Q(7, 16) / (1 + Q(63, 16)) >= Q(8, 100) and Q(3, 5) > Q(10, 17))

# 3. Rising. Units p_alpha = 1; y = P^2, M, Mo, Z, k = kappa. Derivative of p_tau/p_alpha and of f_+
Zn = der(pt, flow) * a - pt * der(a, flow)                           # (p_tau/a)' a^2
check("(p_tau/p_alpha)' at p_alpha = 1", (Zn.sub('a', 1) - (Gm - 2 * hs - (4 * (u - t) + Mo) * pt)).zero())
Z, sg, U = var('Z sg U')
rate = lambda s0: 4 * (1 - y - M) + Mo - (4 + 2 * sg * Z) * s0       # (log p_alpha)' - s0 mu', mu' = 4+2 s Z
check("(log p_alpha)'-mu' = -4P^2-q-2sZ with q = 4M-M'", (rate(1) - (-4 * y - (4 * M - Mo) - 2 * sg * Z)).zero())
# corner values of the affine function (Z = -z <= 0, U > 0), d = 4 - max k_j =: w
w = var('w')[0]
E0 = -4 * y - 4 * M + Mo + 4 * k * z - k * (4 * (1 - y - M) * (1 + z) - y + Mo * z)
E1 = E0.sub('Mo', (4 - w) * M)
c1 = E1.sub('M', 0).sub('y', z ** 2); c2 = E1.sub('M', 0).sub('y', 1); c3 = E1.sub('y', z ** 2).sub('M', 1 - z ** 2)
check("corner (z^2,0)", (c1 - (-4 * z ** 2 + k * (-4 + 5 * z ** 2 + 4 * z ** 3))).zero())
check("corner (1,0)", (c2 - (-4 + 4 * k * z + k)).zero())
check("corner (z^2,1-z^2)", (c3 - (-4 * z ** 2 + k * z ** 2 + 4 * k * z ** 3 - w * (1 - z ** 2) * (1 - k * z))).zero())
box = {'z': (0, 1), 'k': (0, Q(1, 2))}; bw = dict(box, w=(0, 4))
check("corner (z^2,0) <= -4k+(9k-4)z^2 on 0 <= z <= 1, 0 <= k <= 1/2", le(c1 - (-4 * k + (9 * k - 4) * z ** 2), box))
check("corner (1,0) <= -3/2", le(c2, box, Q(-3, 2)))
check("corner (z^2,1-z^2) <= -(3/2)z^2-(d/2)(1-z^2) for 0 <= d <= 4", le(c3 + Q(3, 2) * z ** 2 + w / 2 * (1 - z ** 2), bw))
control("corner (1,0) <= -3/2 also for kappa up to 1", le(c2, {'z': (0, 1), 'k': (0, 1)}, Q(-3, 2)))
control("corner (z^2,1-z^2) stays negative for matter with k = 5 (d = -1)", c3.sub('w', -1).sub('z', 0).sub('k', Q(1, 2)).d.get((), 0) < 0)
# U <= 0, P <= 1, Z = -z: q = 4M-M'
q = var('q')[0]
e = -4 * y - q + 4 * k * z + k * y - k * z * (4 - 4 * y - q)
check("U <= 0, P <= 1, Z <= 0: E <= -(3/2)P^2-q/2", le(e + Q(3, 2) * y + q / 2, {'z': (0, 1), 'k': (0, Q(1, 2)), 'y': (0, 1), 'q': (0, 50)}))
Pp = var('Pp')[0]
check("U <= 0, P >= 1, Z <= 0: the sum is -1.3P^2+2P-2.2-0.45q",
      (-4 * Pp ** 2 - q + 2 * Pp + Pp ** 2 / 2 + Q(55, 100) * (4 * Pp ** 2 - 4 + q) - (-Q(13, 10) * Pp ** 2 + 2 * Pp - Q(22, 10) - Q(45, 100) * q)).zero()
      and 4 - 4 * Q(13, 10) * Q(22, 10) < 0)
check("Z >= 0: 8k_0P <= 2k_0+8k_0P^2", (2 + 8 * Pp ** 2 - 8 * Pp - 2 * (1 - 2 * Pp) ** 2).zero())
kk = K0 + (Q(1, 2) - K0) * x                                         # kappa between k_0 and 1/2, s = 2(kappa-k_0)/(1-2k_0) = x
check("4 kappa-2s = 4k_0(1-x) lies between 0 and 8k_0", (4 * kk - 2 * x - 4 * K0 * (1 - x)).zero())
check("Z >= 0, U > 0: -(7/2)y-dM-4k_0(1-y-M)+2k_0+8k_0y <= -2k_0-2y-(d/2)M for k_0 <= 1/8, k_0 <= d/16",
      le(-Q(7, 2) * y - 16 * K0 * M - 4 * K0 * (1 - y - M) + 2 * K0 + 8 * K0 * y + 2 * K0 + 2 * y + 8 * K0 * M, {'y': (0, 1), 'M': (0, 1), 'K0': (0, Q(1, 8))}))
# controls at P = 0 (Z = 0, U = 1-M): E = -q-kappa G_U
def E_at_rest(GU, Mv, kexp, kap): return -(4 * Q(Mv) - kexp * Q(Mv)) - Q(kap) * Q(GU)
check("type IX at P = 0 on the wall: E = -4 kappa < 0", E_at_rest(4, 0, 0, Q(1, 8)) == -Q(1, 2))
control("type VIII at P = 0 on the axis of the channel (G_U = -2): E < 0", E_at_rest(-2, 0, 0, Q(1, 8)) < 0)
control("positive cosmological constant (k = 6) at P = 0, U = 0: E < 0", E_at_rest(0, 1, 6, Q(1, 2)) < 0)
control("matter with k = 9/2 at P = 0, U = 0: E < 0", E_at_rest(0, 1, Q(9, 2), Q(1, 2)) < 0)
control("a flat wall W = 1, G = 0 at P = 0: E < 0", E_at_rest(0, 0, 0, Q(1, 2)) < 0)

# 4. Multipliers
F0, F1, F2, En, l, Pi, De, e2 = var('F0 F1 F2 En l Pi De e2')
H = En - Pi ** 2
check("on O: F-c_2H = (D_0-lE)+F_1 Pi+l Pi^2 with c_2 = -F_2+l, D_0 = F_0+F_2E",
      (F0 + F1 * Pi + F2 * Pi ** 2 - (l - F2) * H - ((F0 + F2 * En - l * En) + F1 * Pi + l * Pi ** 2)).zero())
# 4l(D_0-lE) with l = D_0/(2E+e): times (2E+e)^2 it is 4D_0^2(E+e); and 4(E+e)^2 >= (2E+e)^2
check("on O: 4l(D_0-lE)(2E+e)^2 = 4D_0^2(E+e)", (4 * De * (De * (2 * En + e2) - De * En) - 4 * De ** 2 * (En + e2)).zero())
check("  4(E+e)^2-(2E+e)^2 = 4Ee+3e^2 >= 0", (4 * (En + e2) ** 2 - (2 * En + e2) ** 2 - 4 * En * e2 - 3 * e2 ** 2).zero())
# D: variables b-momentum pb, V = e^{4 alpha}(W_1-W_2), V2, T1 = e^{4 alpha-2b}, T8 = e^{4 alpha-8b}; f_alpha, f_b, f_a, f_p are free symbols
pb, V, V2, T1, T8, fal, fb, fa, fp, cc = var('pb V V2 T1 T8 fal fb fa fp cc')
Uu = V - 4 * T1 + T8; GG = 4 * V + 6 * V2 + 8 * T1 - 8 * T8
check("on D: e^{4 alpha}G-4U = 6V_2+24e^{4al-2b}-12e^{4al-8b}", (GG - 4 * Uu - 6 * V2 - 24 * T1 + 12 * T8).zero())
F = -(2 * a * fal - 2 * pb * fb + (4 * Uu + Mo) * fa + GG * fp)
a0 = -2 * a * fal + 2 * pb * fb - (4 * T8 - 16 * T1 + Mo) * fa - (8 * T1 - 8 * T8) * fp
E00 = a ** 2 - pb ** 2 + 4 * T1 - T8 - M
Hd = a ** 2 - pb ** 2 - Pi ** 2 - Uu - M
check("on D: H = E_0-V-Pi^2", (Hd - (E00 - V - Pi ** 2)).zero())
check("on D: F-c_2H = (a_0-c_2E_0)+(a_1+c_2)V+a_2V_2+c_2Pi^2, a_1 = -4(f_a+f_p), a_2 = -6f_p",
      (F - cc * Hd - ((a0 - cc * E00) + (-4 * (fa + fp) + cc) * V - 6 * fp * V2 + cc * Pi ** 2)).zero())
control("the same with a_2 = 0", (F - cc * Hd - ((a0 - cc * E00) + (-4 * (fa + fp) + cc) * V + cc * Pi ** 2)).zero())

# 5. Negative cosmological constant: a = p, t = tau, to = dtau/da, V, Vo = dV/da
to, Vo, V1, V3, k1, k3, qq = var('to Vo V1 V3 k1 k3 qq')
fl = {'a': Vo - to, 't': 2 * a * to}
NN = 1 + a ** 2 + t
check("(N^2)' = 2pV', that is N' = xi V'", (der(NN, fl) - 2 * a * Vo).zero())
check("xi' = ((1-xi^2)V'-tau')/N", (der(a ** 2, fl) * NN - a ** 2 * der(NN, fl) - 2 * a * ((1 + t) * Vo - to * NN)).zero())
check("(1+p^2+2 tau)' = 2p(V'+tau')", (der(1 + a ** 2 + 2 * t, fl) - 2 * a * (Vo + to)).zero())
F = -(2 * a * fal + (k1 * V1 + k3 * V3 - to) * fp); a0 = -2 * a * fal + to * fp; E00 = a ** 2 + t; Hn = E00 - qq ** 2 - V1 - V3
check("F-c_2H = (a_0-c_2E_0)+sum (c_2-k_jf_p)V_j+c_2q^2",
      (F - cc * Hn - ((a0 - cc * E00) + (cc - k1 * fp) * V1 + (cc - k3 * fp) * V3 + cc * qq ** 2)).zero())
# rate at H = 0, q = 0: ((k-(1-del)kap)p^2+...)/p. With kap = 6, k = 4 a small del works; for the opposite sign of lambda it does not
check("Lambda < 0: k-(1-d)kap < 0 for k = 4, kap = 6, d = 1/4", 4 - (1 - Q(1, 4)) * 6 < 0)
control("a term with k = kap = 6 in V instead: k-(1-d)kap < 0", 6 - (1 - Q(1, 4)) * 6 < 0)

# 6. Zero-point energy: W_1 = 16 e^{4b} d^2+O(d^4), d^2 = 3y^2, and (4 sqrt 3)^2 = 48
check("U = 48 e^{4(al+b)} y^2-4e^{4al-2b}: 2*(4d)^2/2 = 16 d^2 = 48 y^2 and (4 sqrt 3)^2 = 48", 2 * Q(16, 2) * 3 == 48 and 16 * 3 == 48)

print("%d problems" % len(bad))
print("RESULT ALL CHECKS PASSED" if not bad else "RESULT NOT PASSED")
sys.exit(1 if bad else 0)

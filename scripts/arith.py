"""Interval arithmetic and finite interpolation matrices extracted from the
earlier PC-6135 Mie verifier (contribution 6981, verify_pc6135.py).
All interval endpoints are integers on a fixed dyadic grid.
"""
if not __debug__:
    raise RuntimeError("run with assertions enabled")
import math
from fractions import Fraction as F
P_BITS = 192
ONE = 1 << P_BITS


def up_div(a: int, b: int) -> int:
    return -((-a) // b)


class DI:
    """Outward-rounded dyadic interval [lo * 2^{-192}, hi * 2^{-192}]."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo: int, hi: int):
        if lo > hi:
            raise ValueError(f"Inverted DI: {lo} > {hi}")
        self.lo = lo
        self.hi = hi

    @staticmethod
    def from_int(n: int) -> "DI":
        v = n << P_BITS
        return DI(v, v)

    @staticmethod
    def from_frac(x) -> "DI":
        x = F(x)
        num, den = x.numerator << P_BITS, x.denominator
        return DI(num // den, up_div(num, den))

    @staticmethod
    def iv_frac(a, b) -> "DI":
        da, db = DI.from_frac(a), DI.from_frac(b)
        return DI(da.lo, db.hi)

    @staticmethod
    def hull(a: "DI", b: "DI") -> "DI":
        return DI(min(a.lo, b.lo), max(a.hi, b.hi))

    def __add__(self, o) -> "DI":
        if isinstance(o, CDI):
            return NotImplemented
        if isinstance(o, int):
            v = o << P_BITS
            return DI(self.lo + v, self.hi + v)
        return DI(self.lo + o.lo, self.hi + o.hi)

    __radd__ = __add__

    def __neg__(self) -> "DI":
        return DI(-self.hi, -self.lo)

    def __sub__(self, o) -> "DI":
        if isinstance(o, CDI):
            return NotImplemented
        if isinstance(o, int):
            v = o << P_BITS
            return DI(self.lo - v, self.hi - v)
        return DI(self.lo - o.hi, self.hi - o.lo)

    def __rsub__(self, o) -> "DI":
        if isinstance(o, int):
            v = o << P_BITS
            return DI(v - self.hi, v - self.lo)
        return DI(o.lo - self.hi, o.hi - self.lo)

    def __mul__(self, o) -> "DI":
        if isinstance(o, CDI):
            return NotImplemented
        if isinstance(o, int):
            if o >= 0:
                return DI(self.lo * o, self.hi * o)
            return DI(self.hi * o, self.lo * o)
        a, b, c, d = self.lo, self.hi, o.lo, o.hi
        if a >= 0 and c >= 0:
            return DI((a * c) >> P_BITS, up_div(b * d, ONE))
        p1, p2, p3, p4 = a * c, a * d, b * c, b * d
        return DI(min(p1, p2, p3, p4) >> P_BITS, up_div(max(p1, p2, p3, p4), ONE))

    __rmul__ = __mul__

    def recip(self) -> "DI":
        if self.lo <= 0 <= self.hi:
            raise ZeroDivisionError("DI recip contains 0")
        num = ONE * ONE
        return DI(num // self.hi, up_div(num, self.lo))

    def __truediv__(self, o) -> "DI":
        if isinstance(o, int):
            if o == 0:
                raise ZeroDivisionError
            if o > 0:
                return DI(self.lo // o, up_div(self.hi, o))
            return DI((-self.hi) // (-o), up_div(-self.lo, -o))
        return self * o.recip()

    def __rtruediv__(self, o) -> "DI":
        return self.recip() * o

    def sqrt(self) -> "DI":
        if self.lo < 0:
            raise ValueError("sqrt of negative DI")
        lo_s = math.isqrt(self.lo << P_BITS)
        hi_arg = self.hi << P_BITS
        hi_s = math.isqrt(hi_arg)
        if hi_s * hi_s < hi_arg:
            hi_s += 1
        return DI(lo_s, hi_s)

    def __pow__(self, k: int) -> "DI":
        if k == 0:
            return DI_ONE
        if k < 0:
            return (self ** (-k)).recip()
        if k == 1:
            return self
        if k == 2:
            a, b = self.lo, self.hi
            if a >= 0:
                return DI((a * a) >> P_BITS, up_div(b * b, ONE))
            if b <= 0:
                return DI((b * b) >> P_BITS, up_div(a * a, ONE))
            mx = max(-a, b)
            return DI(0, up_div(mx * mx, ONE))
        half = self ** (k >> 1)
        sq = half ** 2
        return sq * self if (k & 1) else sq

    def __abs__(self) -> "DI":
        if self.lo >= 0:
            return self
        if self.hi <= 0:
            return -self
        return DI(0, max(-self.lo, self.hi))

    def abs_upper_int(self) -> int:
        return max(-self.lo, self.hi)

    def abs_upper_di(self) -> "DI":
        u = max(-self.lo, self.hi)
        return DI(u, u)

    def upper_di(self) -> "DI":
        return DI(self.hi, self.hi)

    def lower_di(self) -> "DI":
        return DI(self.lo, self.lo)

    def mid_di(self) -> "DI":
        m = (self.lo + self.hi) >> 1
        return DI(m, m)

    def rad_di(self) -> "DI":
        m = (self.lo + self.hi) >> 1
        r = max(m - self.lo, self.hi - m)
        return DI(r, r)

    def to_float_low(self) -> float:
        return self.lo / ONE

    def to_float_high(self) -> float:
        return self.hi / ONE

    def to_float_mid(self) -> float:
        return ((self.lo + self.hi) >> 1) / ONE


DI_ZERO = DI(0, 0)
DI_ONE = DI(ONE, ONE)


class CDI:
    """Complex outward-rounded dyadic rectangle re + i * im."""
    __slots__ = ("re", "im")

    def __init__(self, re, im=DI_ZERO):
        self.re = re if isinstance(re, DI) else DI.from_int(re)
        self.im = im if isinstance(im, DI) else DI.from_int(im)

    def __add__(self, o):
        if isinstance(o, CDI):
            return CDI(self.re + o.re, self.im + o.im)
        return CDI(self.re + o, self.im)

    __radd__ = __add__

    def __neg__(self):
        return CDI(-self.re, -self.im)

    def __sub__(self, o):
        if isinstance(o, CDI):
            return CDI(self.re - o.re, self.im - o.im)
        return CDI(self.re - o, self.im)

    def __rsub__(self, o):
        return (-self) + o

    def __mul__(self, o):
        if isinstance(o, CDI):
            return CDI(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)
        return CDI(self.re * o, self.im * o)

    __rmul__ = __mul__

    def __truediv__(self, o):
        if isinstance(o, CDI):
            den = (o.re ** 2) + (o.im ** 2)
            return CDI((self.re * o.re + self.im * o.im) / den, (self.im * o.re - self.re * o.im) / den)
        return CDI(self.re / o, self.im / o)

    def __rtruediv__(self, o):
        return CDI(o) / self

    def __pow__(self, k: int):
        if k == 0:
            return CDI(DI_ONE, DI_ZERO)
        if k == 1:
            return self
        half = self ** (k >> 1)
        sq = half * half
        return sq * self if (k & 1) else sq

    def conj(self):
        return CDI(self.re, -self.im)

    def abs_di(self) -> DI:
        return ((self.re ** 2) + (self.im ** 2)).sqrt()


CDI_I = CDI(DI_ZERO, DI_ONE)


def _compute_pi() -> DI:
    def atan_inv(q: int, terms: int) -> DI:
        x = DI.from_frac(F(1, q))
        x2 = x * x
        cur = x
        s = DI_ZERO
        for k in range(terms):
            term = cur / (2 * k + 1)
            s = (s + term) if (k % 2 == 0) else (s - term)
            cur = cur * x2
        rem = cur.hi // (2 * terms + 1) + 2
        return DI(s.lo - rem, s.hi + rem)

    return 16 * atan_inv(5, 145) - 4 * atan_inv(239, 45)


def _compute_ln2() -> DI:
    ninth = DI.from_frac(F(1, 9))
    cur = DI.from_frac(F(2, 3))
    s = DI_ZERO
    for k in range(110):
        s = s + cur / (2 * k + 1)
        cur = cur * ninth
    rem = cur.hi + 2
    return DI(s.lo - rem, s.hi + rem)


PI = _compute_pi()
TWO_PI = PI * 2
HALF_PI = PI / 2
LN2 = _compute_ln2()
SQRT3 = DI.from_int(3).sqrt()
SQRT7 = DI.from_int(7).sqrt()
B_CONST = SQRT3 / 2


def _exp_small(r: DI, terms: int = 26) -> DI:
    assert r.abs_upper_int() <= (ONE // 40)
    s = DI_ONE
    term = DI_ONE
    for k in range(1, terms + 1):
        term = (term * r) / k
        s = s + term
    rem = (term.abs_upper_int() >> 4) + 2
    return DI(s.lo - rem, s.hi + rem)


_LN2_64 = LN2 / 64
_E1_64 = _exp_small(_LN2_64, 34)
_EXP_TAB = [DI_ONE]
for _j in range(1, 64):
    _EXP_TAB.append(_EXP_TAB[-1] * _E1_64)


def _exp_point(x_int: int) -> DI:
    if x_int < -(800 << P_BITS):
        return DI(0, 1)
    x = DI(x_int, x_int)
    step_m = (_LN2_64.lo + _LN2_64.hi) >> 1
    m = (2*x_int+step_m)//(2*step_m)
    r = x - _LN2_64 * m
    er = _exp_small(r, 26)
    q, j = divmod(m, 64)
    eb = _EXP_TAB[j] * er
    if q >= 0:
        return DI(eb.lo << q, eb.hi << q)
    sh = -q
    if sh > P_BITS + 10:
        return DI(0, 1 if eb.hi > 0 else 0)
    return DI(eb.lo >> sh, up_div(eb.hi, 1 << sh))


def exp_di(x: DI) -> DI:
    if x.lo == x.hi:
        return _exp_point(x.lo)
    return DI(_exp_point(x.lo).lo, _exp_point(x.hi).hi)


def _sincos_small(r: DI, terms: int = 26):
    # |r| <= pi/4 + 0.01 < 0.8
    assert r.abs_upper_int() <= (ONE * 4) // 5
    r2 = r * r
    c_s, cur_c = DI_ONE, DI_ONE
    s_s, cur_s = r, r
    for k in range(1, terms + 1):
        cur_c = (cur_c * r2) / ((2 * k - 1) * (2 * k))
        c_s = (c_s - cur_c) if (k % 2 == 1) else (c_s + cur_c)
        cur_s = (cur_s * r2) / ((2 * k) * (2 * k + 1))
        s_s = (s_s - cur_s) if (k % 2 == 1) else (s_s + cur_s)
    rc = cur_c.abs_upper_int() + 2
    rs = cur_s.abs_upper_int() + 2
    return DI(s_s.lo - rs, s_s.hi + rs), DI(c_s.lo - rc, c_s.hi + rc)


def _sincos_point(y_int: int):
    y = DI(y_int, y_int)
    hp_m = (HALF_PI.lo + HALF_PI.hi) >> 1
    q = (2*y_int+hp_m)//(2*hp_m)
    r = y - HALF_PI * q
    sr, cr = _sincos_small(r, 26)
    qm = q & 3
    if qm == 0:
        return sr, cr
    if qm == 1:
        return cr, -sr
    if qm == 2:
        return -sr, -cr
    return -cr, sr


def sincos_di(y: DI):
    if y.lo == y.hi:
        return _sincos_point(y.lo)
    # Use centered Taylor enclosure sin(y_m + dr), cos(y_m + dr) with |sin'|, |cos'| <= 1!
    ym = (y.lo + y.hi) >> 1
    rad = max(ym - y.lo, y.hi - ym)
    if rad >= (ONE // 4):
        return DI(-ONE, ONE), DI(-ONE, ONE)
    sm, cm = _sincos_point(ym)
    # |sin(ym + d) - (sm + cm * d)| <= d^2 / 2
    d_iv = DI(-rad, rad)
    d2_half = up_div(rad * rad, 2 * ONE) + 2
    s_iv = sm + cm * d_iv
    c_iv = cm - sm * d_iv
    return DI(max(-ONE, s_iv.lo - d2_half), min(ONE, s_iv.hi + d2_half)), DI(max(-ONE, c_iv.lo - d2_half), min(ONE, c_iv.hi + d2_half))


def cexp_cdi(z: CDI) -> CDI:
    er = exp_di(z.re)
    si, ci = sincos_di(z.im)
    return CDI(er * ci, er * si)

H_LOW = DI.from_frac(F(17, 50))
H_HIGH = DI.from_frac(F(27, 50))
KAPPA = PI / 36
LAM = PI / B_CONST
RESIDUES = [0, 1, 3, 4, 7, 9, 12, 13, 16, 19, 21, 25, 27, 28, 31]
NODES = RESIDUES[1:]
TV = [DI.from_frac(F(j - 15, 18)) for j in range(63)]


def _conv_cdi(a, c):
    out = [CDI(DI_ZERO) for _ in range(len(a) + len(c) - 1)]
    for i, x in enumerate(a):
        for j, y in enumerate(c):
            out[i + j] = out[i + j] + x * y
    return out


_ATOMS = [[-cexp_cdi(CDI_I * (PI * a / 18)), CDI(DI.from_int(2)), -cexp_cdi(-CDI_I * (PI * a / 18))] for a in RESIDUES]
P_POLY = [CDI(DI_ONE)]
for _qf in _ATOMS:
    P_POLY = _conv_cdi(P_POLY, _qf)

COLS = []
for _a in range(15):
    _base = [CDI(DI_ONE)]
    for _r in range(15):
        if _r != _a:
            _base = _conv_cdi(_base, _ATOMS[_r])
    COLS.append([CDI(DI_ZERO)] + [(KAPPA ** 2 * 4) * z for z in _base] + [CDI(DI_ZERO)])
    _ra = RESIDUES[_a]
    _deriv = [CDI_I * KAPPA * cexp_cdi(CDI_I * (PI * _ra / 18)), CDI(DI_ZERO),
              -CDI_I * KAPPA * cexp_cdi(-CDI_I * (PI * _ra / 18))]
    COLS.append(_conv_cdi(_deriv, _base))
COLS.append(P_POLY)

Q_NODE, D_NODE = {}, {}
for i in range(30):
    n=RESIDUES[i//2]
    w=cexp_cdi(-CDI_I*(KAPPA*n))/4
    o=[CDI(0)]*63
    for j,z in enumerate(COLS[i]):
        o[2*j]=o[2*j]+w.conj()*z
        o[2*j+1]=o[2*j+1]+z/2
        o[2*j+2]=o[2*j+2]+w*z
    COLS[i]=o
P_POLY=[q for x in P_POLY for q in (CDI(0),x)]+[CDI(0)]
COLS[30]=P_POLY
TV=[DI.from_frac(F(j-31,36))for j in range(63)]

for _n in RESIDUES:
    _qv, _dv = KAPPA ** 2 * 4, DI_ZERO
    for _a in RESIDUES:
        if _a != _n:
            _ang = KAPPA * (_n - _a)
            _sn, _cs = sincos_di(_ang)
            _qv = _qv * (_sn * _sn * 4)
            _dv = _dv + (KAPPA * 2) * (_cs / _sn)
    Q_NODE[_n], D_NODE[_n] = _qv, _dv

FOURIER_MAT = [[DI_ZERO] * 31 for _ in range(28)]
for _ni, _n in enumerate(NODES):
    for _ci, _col in enumerate(COLS):
        _dmp = H_LOW if _ci == 30 else H_HIGH
        _val, _der = CDI(DI_ZERO), CDI(DI_ZERO)
        for _j, _freq in enumerate(TV):
            _den = CDI(_dmp, -_freq)
            _wave = cexp_cdi(CDI(-PI * _n) / (_den * (B_CONST ** 2)) + (PI * H_HIGH * _n)) / (_den * (B_CONST * Q_NODE[_n]))
            _val = _val - _col[_j] * _wave
            _der = _der + _col[_j] * _wave * (CDI(D_NODE[_n] - PI * H_HIGH) + CDI(PI) / (_den * (B_CONST ** 2)))
        FOURIER_MAT[2 * _ni][_ci] = _val.re
        FOURIER_MAT[2 * _ni + 1][_ci] = _der.re


def _invert_di_matrix(M):
    n = len(M)
    aug = [[M[r][c] for c in range(n)] + [DI_ONE if r == c else DI_ZERO for c in range(n)] for r in range(n)]
    for i in range(n):
        piv = aug[i][i]
        assert piv.lo > 0 or piv.hi < 0
        inv_p = piv.recip()
        aug[i] = [x * inv_p for x in aug[i]]
        aug[i][i] = DI_ONE
        for k in range(n):
            if k == i:
                continue
            f = aug[k][i]
            row_i = aug[i]
            row_k = aug[k]
            for c in range(i + 1, 2 * n):
                row_k[c] = row_k[c] - f * row_i[c]
            row_k[i] = DI_ZERO
    return [row[n:] for row in aug]


R_MAT = [[FOURIER_MAT[r][c + 2] for c in range(28)] for r in range(28)]
INV_PLUS = _invert_di_matrix([[(DI_ONE if r == c else DI_ZERO) - R_MAT[r][c] for c in range(28)] for r in range(28)])
INV_MINUS = _invert_di_matrix([[(DI_ONE if r == c else DI_ZERO) + R_MAT[r][c] for c in range(28)] for r in range(28)])
FIXED_SUM = [DI.from_frac(F(22, 25)) * FOURIER_MAT[i][0] for i in range(28)]
FIXED_DIFF = [DI.from_frac(F(6, 500)) * FOURIER_MAT[i][30] for i in range(28)]

ZD = [[CDI(DI_ZERO, -PI * t) for t in TV], [CDI(PI * DI.from_frac(F(1, 5)), -PI * t) for t in TV]]
ZF = [[CDI(PI) * (CDI(DI.from_frac(F(4, 3))) / CDI(kv, -t) - H_LOW) for t in TV] for kv in (H_LOW, H_HIGH)]
LF = [[CDI(DI_ONE) / (CDI(kv, -t) * B_CONST) for t in TV] for kv in (H_LOW, H_HIGH)]
TAIL_TV = DI.hull(
    sum((P_POLY[j].abs_di().upper_di() * PI * abs(TV[j]) for j in range(63)), DI_ZERO).upper_di(),
    sum((P_POLY[j].abs_di().upper_di() * (PI ** 2) * (TV[j] ** 2) / 2 for j in range(63)), DI_ZERO).upper_di(),
).upper_di()

# Direct and transformed exponents with common damping removed.
ZV_ALL = []
for _kind in range(2):
    for _j in range(63):
        ZV_ALL.append(ZD[_kind][_j])
        ZV_ALL.append(ZF[_kind][_j])

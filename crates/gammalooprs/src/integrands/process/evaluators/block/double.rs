//! Block programs in double-double arithmetic, for the few points where binary64 loses too many digits.
use super::*;

/// `LANES` double-double numbers.
#[repr(C, align(64))]
#[derive(Clone, Copy)]
pub(crate) struct Wide {
    pub(crate) h: [f64; LANES],
    pub(crate) l: [f64; LANES],
}
pub(crate) const WIDE_ZERO: Wide = Wide { h: [0.0; LANES], l: [0.0; LANES] };

/// One double-double number.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Dd(pub(crate) f64, pub(crate) f64);

impl Dd {
    /// The binary64 number on the other side of the value than the rounded one; the same if that is exact.
    pub(crate) fn other_side(self) -> f64 {
        if self.1 > 0.0 {
            self.0.next_up()
        } else if self.1 < 0.0 {
            self.0.next_down()
        } else {
            self.0
        }
    }
    #[inline(always)]
    pub(crate) fn add(self, o: Self) -> Self {
        let s = self.0 + o.0;
        let v = s - self.0;
        let e = (self.0 - (s - v)) + (o.0 - v) + (self.1 + o.1);
        let h = s + e;
        Dd(h, e - (h - s))
    }
    #[inline(always)]
    pub(crate) fn neg(self) -> Self {
        Dd(-self.0, -self.1)
    }
    #[inline(always)]
    pub(crate) fn sub(self, o: Self) -> Self {
        self.add(o.neg())
    }
    #[inline(always)]
    pub(crate) fn mul(self, o: Self) -> Self {
        let p = self.0 * o.0;
        let e = self.0.mul_add(o.0, -p) + (self.0 * o.1 + self.1 * o.0);
        let h = p + e;
        Dd(h, e - (h - p))
    }
    #[inline(always)]
    pub(crate) fn div(self, o: Self) -> Self {
        let q = self.0 / o.0;
        let r = self.sub(o.mul(Dd(q, 0.0)));
        let q2 = r.0 / o.0;
        let r = r.sub(o.mul(Dd(q2, 0.0)));
        Dd(q, 0.0).add(Dd(q2, 0.0)).add(Dd(r.0 / o.0, 0.0))
    }
    #[inline(always)]
    pub(crate) fn sqrt(self) -> Self {
        if self.0 == 0.0 {
            return Dd(0.0, 0.0);
        }
        let x = self.0.sqrt();
        let r = self.sub(Dd(x, 0.0).mul(Dd(x, 0.0)));
        Dd(x, 0.0).add(Dd(r.0 / (2.0 * x), 0.0))
    }
    pub(crate) fn exp(self) -> Self {
        if !(self.0.abs() < 700.0) {
            return Dd(self.0.exp(), 0.0);
        }
        const LN2: Dd = Dd(std::f64::consts::LN_2, 2.319_046_813_846_299_6e-17);
        let k = (self.0 / LN2.0).round();
        let r = self.sub(LN2.mul(Dd(k, 0.0)));
        let r = Dd(r.0 / 64.0, r.1 / 64.0);
        let mut sum = Dd(1.0, 0.0);
        for n in (1..=13).rev() {
            sum = sum.mul(r).div(Dd(n as f64, 0.0)).add(Dd(1.0, 0.0));
        }
        for _ in 0..6 {
            sum = sum.mul(sum);
        }
        let scale = 2.0_f64.powi(k as i32);
        Dd(sum.0 * scale, sum.1 * scale)
    }
    pub(crate) fn ln(self) -> Self {
        let y = Dd(self.0.ln(), 0.0);
        y.add(self.mul(y.neg().exp())).sub(Dd(1.0, 0.0))
    }
    pub(crate) fn powf(self, e: Self) -> Self {
        let twice = 2.0 * e.0;
        if e.1 == 0.0 && twice.fract() == 0.0 && twice.abs() < 64.0 {
            // integer and half-integer powers
            if twice % 2.0 == 0.0 { self.powi(e.0 as i32) } else { self.sqrt().powi(twice as i32) }
        } else {
            e.mul(self.ln()).exp()
        }
    }
    pub(crate) fn powi(self, e: i32) -> Self {
        let (mut base, mut out, mut n) = (self, Dd(1.0, 0.0), e.unsigned_abs());
        while n > 0 {
            if n & 1 == 1 {
                out = out.mul(base);
            }
            base = base.mul(base);
            n >>= 1;
        }
        if e < 0 { Dd(1.0, 0.0).div(out) } else { out }
    }
}

impl Wide {
    #[inline(always)]
    pub(crate) fn lane(&self, l: usize) -> Dd {
        Dd(self.h[l], self.l[l])
    }
    #[inline(always)]
    pub(crate) fn set(&mut self, l: usize, x: Dd) {
        (self.h[l], self.l[l]) = (x.0, x.1);
    }
    #[inline(always)]
    pub(crate) fn map(&self, f: impl Fn(Dd) -> Dd) -> Self {
        let mut out = WIDE_ZERO;
        for l in 0..LANES {
            out.set(l, f(self.lane(l)));
        }
        out
    }
    #[inline(always)]
    pub(crate) fn zip(&self, other: &Self, f: impl Fn(Dd, Dd) -> Dd) -> Self {
        let mut out = WIDE_ZERO;
        for l in 0..LANES {
            out.set(l, f(self.lane(l), other.lane(l)));
        }
        out
    }
    pub(crate) fn splat(x: Dd) -> Self {
        Self { h: [x.0; LANES], l: [x.1; LANES] }
    }
}

#[derive(Clone, Copy)]
pub(crate) struct WideSlot {
    re: Wide,
    im: Wide,
}

impl BlockProgram {
    /// Functions in the program with the flags of their arguments (diagnostics).
    pub(crate) fn functions(&self) -> String {
        let mut out = std::collections::BTreeMap::<(u32, u32, u16), usize>::new();
        let mut pc = 0;
        loop {
            match self.code[pc] as u32 >> 2 {
                CC | RC | RR | KC | KR => pc += 2 + 2 * self.code[pc + 1] as usize,
                C1 | R1 => pc += 2 + self.code[pc + 1] as usize,
                STORE => pc += 2,
                POW => {
                    *out.entry((POW, self.code[pc] as u32 & 1, self.code[pc + 3])).or_default() += 1;
                    pc += 4;
                }
                FUN => {
                    *out.entry((FUN, self.code[pc + 2] as u32, self.code[pc + 5])).or_default() += 1;
                    pc += 4 + 2 * self.code[pc + 3] as usize;
                }
                _ => return format!("{out:?}"),
            }
        }
    }

    /// [`Self::evaluate_lanes`] in double-double arithmetic; functions of complex arguments give NaN.
    pub(crate) fn evaluate_wide<'a>(
        &self,
        slots: &mut Vec<WideSlot>,
        parameter: impl Fn(u32) -> (&'a Wide, &'a Wide),
    ) {
        if slots.len() < self.slot_count {
            slots.resize(self.slot_count, WideSlot { re: WIDE_ZERO, im: WIDE_ZERO });
        }
        for (s, c) in slots.iter_mut().zip(&self.constants) {
            *s = WideSlot { re: Wide::splat(c.0), im: Wide::splat(c.1) };
        }
        for &(i, s) in &self.inputs {
            let (re, im) = parameter(i);
            slots[s as usize] = WideSlot { re: *re, im: *im };
        }
        #[cfg(target_arch = "x86_64")]
        if isa() == 2 && is_x86_feature_detected!("fma") {
            // SAFETY: the features are checked.
            unsafe { self.run_wide_avx512(slots) };
            return;
        }
        self.run_wide(slots);
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx512f,fma")]
    unsafe fn run_wide_avx512(&self, slots: &mut [WideSlot]) {
        self.run_wide(slots);
    }

    #[inline(always)]
    fn run_wide(&self, slots: &mut [WideSlot]) {
        let code = &self.code;
        let mut pc = 0;
        let (mut x, mut y) = (WIDE_ZERO, WIDE_ZERO);
        let plus = |a: &Wide, b: &Wide| a.zip(b, Dd::add);
        let times = |a: &Wide, b: &Wide| a.zip(b, Dd::mul);
        let minus = |a: &Wide| a.map(Dd::neg);
        loop {
            let (kind, rot) = (code[pc] as u32 >> 2, code[pc] & 3);
            match kind {
                CC | RC | RR | KC | KR => {
                    let n = code[pc + 1] as usize;
                    for pair in code[pc + 2..pc + 2 + 2 * n].chunks_exact(2) {
                        let b = &slots[pair[1] as usize];
                        let (re, im) = if kind == KC || kind == KR {
                            let k = Wide::splat(Dd(self.factors[pair[0] as usize], self.factors_low[pair[0] as usize]));
                            (times(&k, &b.re), if kind == KC { times(&k, &b.im) } else { WIDE_ZERO })
                        } else {
                            let a = &slots[pair[0] as usize];
                            match kind {
                                CC => (
                                    plus(&times(&a.re, &b.re), &minus(&times(&a.im, &b.im))),
                                    plus(&times(&a.re, &b.im), &times(&a.im, &b.re)),
                                ),
                                RC => (times(&a.re, &b.re), times(&a.re, &b.im)),
                                _ => (times(&a.re, &b.re), WIDE_ZERO),
                            }
                        };
                        let (re, im) = match rot {
                            0 => (re, im),
                            1 => (minus(&im), re),
                            2 => (minus(&re), minus(&im)),
                            _ => (im, minus(&re)),
                        };
                        (x, y) = (plus(&x, &re), plus(&y, &im));
                    }
                    pc += 2 + 2 * n;
                }
                C1 | R1 => {
                    let n = code[pc + 1] as usize;
                    for &a in &code[pc + 2..pc + 2 + n] {
                        let a = &slots[a as usize];
                        let (re, im) = (a.re, if kind == C1 { a.im } else { WIDE_ZERO });
                        let (re, im) = match rot {
                            0 => (re, im),
                            1 => (minus(&im), re),
                            2 => (minus(&re), minus(&im)),
                            _ => (im, minus(&re)),
                        };
                        (x, y) = (plus(&x, &re), plus(&y, &im));
                    }
                    pc += 2 + n;
                }
                STORE => {
                    slots[code[pc + 1] as usize] = WideSlot { re: x, im: y };
                    (x, y) = (WIDE_ZERO, WIDE_ZERO);
                    pc += 2;
                }
                POW => {
                    let a = slots[code[pc + 2] as usize];
                    let e = code[pc + 3] as i16 as i32;
                    slots[code[pc + 1] as usize] = if code[pc] & 1 == 1 {
                        WideSlot { re: a.re.map(|x| x.powi(e)), im: WIDE_ZERO }
                    } else {
                        let mut r = a;
                        for _ in 1..e.unsigned_abs() {
                            r = WideSlot {
                                re: plus(&times(&r.re, &a.re), &minus(&times(&r.im, &a.im))),
                                im: plus(&times(&r.re, &a.im), &times(&r.im, &a.re)),
                            };
                        }
                        if e < 0 {
                            let n = plus(&times(&r.re, &r.re), &times(&r.im, &r.im));
                            r = WideSlot { re: r.re.zip(&n, Dd::div), im: minus(&r.im.zip(&n, Dd::div)) };
                        }
                        r
                    };
                    pc += 4;
                }
                FUN => {
                    let n = code[pc + 3] as usize;
                    let a = slots[code[pc + 4] as usize];
                    let rot = code[pc + 5] as u32;
                    // A complex argument whose imaginary part vanishes counts as real.
                    let real = rot & 5 == 4 || (rot & 1 == 0 && a.im.h == [0.0; LANES] && a.im.l == [0.0; LANES]);
                    let nan = WideSlot { re: Wide::splat(Dd(f64::NAN, f64::NAN)), im: WIDE_ZERO };
                    let sign = |x: Dd| if rot & 2 == 2 { x.neg() } else { x };
                    let map = |f: fn(Dd) -> Dd| WideSlot { re: a.re.map(|x| f(sign(x))), im: WIDE_ZERO };
                    slots[code[pc + 1] as usize] = match code[pc + 2] as u32 {
                        SQRT if real => map(Dd::sqrt),
                        EXP if real => map(Dd::exp),
                        LOG if real => map(Dd::ln),
                        5 if real => map(|x| if x.0 < 0.0 { x.neg() } else { x }),
                        POWF if real && code[pc + 7] & 1 == 0 && slots[code[pc + 6] as usize].im.h == [0.0; LANES] => {
                            let e = slots[code[pc + 6] as usize].re;
                            let negative = code[pc + 7] & 2 == 2;
                            let f = |x: Dd, e: Dd| x.powf(if negative { e.neg() } else { e });
                            WideSlot { re: a.re.map(sign).zip(&e, f), im: WIDE_ZERO }
                        }
                        _ => nan,
                    };
                    pc += 4 + 2 * n;
                }
                _ => return,
            }
        }
    }

    /// [`Self::output`] after [`Self::evaluate_wide`].
    pub(crate) fn output_wide(&self, slots: &[WideSlot], k: usize, imaginary: bool) -> Wide {
        let (s, rot) = self.outs[k];
        let s = &slots[s as usize];
        let im = if rot & 4 == 4 { WIDE_ZERO } else { s.im };
        let (re, im) = match rot & 3 {
            0 => (s.re, im),
            1 => (im.map(Dd::neg), s.re),
            2 => (s.re.map(Dd::neg), im.map(Dd::neg)),
            _ => (im, s.re.map(Dd::neg)),
        };
        if imaginary { im } else { re }
    }
}

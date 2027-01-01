//! An MPFR-backed [`MomTropFloat`] for tests beyond binary64.

use std::cmp::Ordering;
use std::ops::{Add, AddAssign, Div, Mul, MulAssign, Neg, Sub, SubAssign};

use rug::Float;
use rug::float::Constant;
use rug::ops::Pow;

use crate::float::MomTropFloat;

/// A float whose operations keep the precision of their left operand.
#[derive(Clone, Debug)]
pub struct TestFloat(pub Float);

impl TestFloat {
    pub fn new(precision: u32, value: f64) -> Self {
        Self(Float::with_val(precision, value))
    }

    fn with_val<V>(&self, value: V) -> Self
    where
        Float: rug::Assign<V>,
    {
        Self(Float::with_val(self.0.prec(), value))
    }
}

impl PartialEq for TestFloat {
    fn eq(&self, other: &Self) -> bool {
        self.0 == other.0
    }
}

impl PartialOrd for TestFloat {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        self.0.partial_cmp(&other.0)
    }
}

macro_rules! impl_operator {
    ($trait:ident, $method:ident) => {
        impl $trait<&TestFloat> for &TestFloat {
            type Output = TestFloat;
            fn $method(self, rhs: &TestFloat) -> TestFloat {
                self.with_val($trait::$method(&self.0, &rhs.0))
            }
        }
        impl $trait<TestFloat> for &TestFloat {
            type Output = TestFloat;
            fn $method(self, rhs: TestFloat) -> TestFloat {
                $trait::$method(self, &rhs)
            }
        }
        impl $trait<&TestFloat> for TestFloat {
            type Output = TestFloat;
            fn $method(self, rhs: &TestFloat) -> TestFloat {
                $trait::$method(&self, rhs)
            }
        }
        impl $trait<TestFloat> for TestFloat {
            type Output = TestFloat;
            fn $method(self, rhs: TestFloat) -> TestFloat {
                $trait::$method(&self, &rhs)
            }
        }
    };
}

macro_rules! impl_assign_operator {
    ($trait:ident, $method:ident) => {
        impl $trait<&TestFloat> for TestFloat {
            fn $method(&mut self, rhs: &TestFloat) {
                $trait::$method(&mut self.0, &rhs.0);
            }
        }
    };
}

impl_operator!(Add, add);
impl_operator!(Sub, sub);
impl_operator!(Mul, mul);
impl_operator!(Div, div);
impl_assign_operator!(AddAssign, add_assign);
impl_assign_operator!(SubAssign, sub_assign);
impl_assign_operator!(MulAssign, mul_assign);

impl Neg for &TestFloat {
    type Output = TestFloat;

    fn neg(self) -> TestFloat {
        self.with_val(-&self.0)
    }
}

impl Neg for TestFloat {
    type Output = TestFloat;

    fn neg(self) -> TestFloat {
        -&self
    }
}

impl MomTropFloat for TestFloat {
    fn one(&self) -> Self {
        self.with_val(1)
    }

    fn ln(&self) -> Self {
        self.with_val(self.0.ln_ref())
    }

    fn exp(&self) -> Self {
        self.with_val(self.0.exp_ref())
    }

    fn cos(&self) -> Self {
        self.with_val(self.0.cos_ref())
    }

    fn sin(&self) -> Self {
        self.with_val(self.0.sin_ref())
    }

    fn powf(&self, power: &Self) -> Self {
        self.with_val((&self.0).pow(&power.0))
    }

    fn sqrt(&self) -> Self {
        self.with_val(self.0.sqrt_ref())
    }

    fn from_isize(&self, value: isize) -> Self {
        self.with_val(value)
    }

    fn from_f64(&self, value: f64) -> Self {
        self.with_val(value)
    }

    fn inv(&self) -> Self {
        self.with_val(self.0.recip_ref())
    }

    fn to_f64(&self) -> f64 {
        self.0.to_f64()
    }

    fn zero(&self) -> Self {
        self.with_val(0)
    }

    fn abs(&self) -> Self {
        self.with_val(self.0.abs_ref())
    }

    fn PI(&self) -> Self {
        self.with_val(Constant::Pi)
    }
}

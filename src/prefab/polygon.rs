use std::ops::AddAssign;

use num_traits::{Float, FloatConst, NumCast, Unsigned, zero};
use num_traits::bounds::UpperBounded;

use crate::prefab::polygonal::{Polygonal, PolygonalSides};
use crate::shapes::{Configuration, Shape, Shaper, ShapingError};

/// Regular polygons with less than 65536 sides.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct Polygon {
    pub(super) sides: u16
}

impl Polygon {
    /// Create a regular polygon with vertices in triangle strip order.
    ///
    /// # Panics
    ///
    /// May panic if `sides` is less than three.
    pub fn new(sides: u16) -> Self {
        if sides < 3 { panic!("degenerate polygon") }

        Self { sides }
    }
}

impl Polygonal for Polygon {
    fn sides(&self) -> PolygonalSides {
        self.sides
    }
}

impl<C, I> Shaper<C, I> for Polygon
where
    C: Float + FloatConst,
    I: AddAssign + Copy + NumCast + Unsigned + UpperBounded,
{
    fn shape(&self, config: Configuration) -> Result<Shape<C, I>, ShapingError> {
        if I::max_value().to_usize().map(|u| u < (self.sides()-1).into()).unwrap_or_default() {
            return Err(ShapingError::IndexOverflow);
        }

        let left_right = self.left_right_front_facing(config.orientation);
        let vertices = self.vertices(left_right);

        if config.prefer_strips {
            Shape::as_strips(vertices, vec![])
        } else {
            let indices = self.indices();

            if config.generate_normals {
                let f0 = zero();
                let f1 = C::one();

                let normals = if config.orientation.is_left() {
                    vec![[f0, f0, -f1]]
                } else {
                    vec![[f0, f0, f1]]
                };

                Shape::with_normals(vertices, normals, indices)
            } else {
                Shape::without_normals(vertices, indices)
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{Polygon, Shape, Shaper};

    fn make_shape(size: u16) -> Shape<f64, u16> {
        Polygon::new(size).shape(Default::default()).expect("Panics occur before this call")
    }

    #[test]
    #[should_panic]
    fn zero_sides() {
        make_shape(0);
    }

    #[test]
    #[should_panic]
    fn two_sides() {
        make_shape(2);
    }

    #[test]
    fn three_sides() {
        make_shape(3);
    }

    #[test]
    fn u8_max_sides() {
        let _: Shape<f32, u8> = Polygon::new(256).shape(Default::default()).unwrap();
    }

    #[test]
    #[should_panic]
    fn u8_overflow() {
        let _: Shape<f32, u8> = Polygon::new(257).shape(Default::default()).expect("ShapingError :");
    }

    #[test]
    fn u16_min_sides() {
        make_shape(257);
    }

    #[test]
    fn max_sides() {
        make_shape(u16::MAX);
    }
}

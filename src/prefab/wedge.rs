use std::ops::{AddAssign, SubAssign};

use num_traits::{cast, Float, FloatConst, NumCast, Unsigned, zero};

use crate::polygon::Polygon;
use crate::prefab::polygonal::{Polygonal, PolygonalSides};
use crate::shapes::{Configuration, Shape, Shaper, ShapingError};
use super::linear_algebra::oriented_plane;

/// Right wedges with regular bases and unit distanced apices.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct Wedge(Polygon);

impl Wedge {
    /// Create a wedge with `sides` base.
    ///
    /// # Panics
    ///
    /// May panic if `sides` is less than three.
    pub fn new(sides: u16) -> Self {
        Self(Polygon::new(sides))
    }

    /// Convert a [`Polygon`] into a wedge.
    pub fn from_polygon(polygon: Polygon) -> Self {
        Self(polygon)
    }
}

impl Polygonal for Wedge {
    fn sides(&self) -> PolygonalSides {
        self.0.sides
    }
}

impl<C, I> Shaper<C, I> for Wedge
where
    C: Float + FloatConst + SubAssign,
    I: AddAssign + Copy + NumCast + Unsigned,
{
    fn shape(&self, config: Configuration) -> Result<Shape<C, I>, ShapingError> {
        let right_left = !self.left_right_front_facing(config.orientation);
        let mut vertices = self.vertices(right_left);
        let radius = self.radius();
        let f0 = zero();
        let f1 = C::one();
        let f2 = f1 + f1;
        let fh = f1 / f2;
        let cos_theta = fh / radius;
        let sin_theta = (f1 - cos_theta.powi(2)).sqrt();
        let apex = sin_theta * radius * if config.orientation.is_left() { -f1 } else { f1 };
        if right_left {
            vertices.push([-fh, f0, apex]);
            vertices.push([fh, f0, apex]);
        } else {
            vertices.push([fh, f0, apex]);
            vertices.push([-fh, f0, apex]);
        }

        let mut indices = self.indices();
        let mut i = Vec::with_capacity(vertices.len());
        i.push(zero());
        i.push(I::one());
        for index in 2..vertices.len() {
            i.push(cast::<_, I>(index).ok_or(ShapingError::IndexOverflow)?);
        }

        let base = [f0, f0, if config.orientation.is_right() { -f1 } else { f1 }];
        let sides = self.0.sides as usize;
        let mut normals = std::iter::repeat_n(base, sides - 2).collect::<Vec<_>>();

        let offset: usize = sides.is_multiple_of(2).into();
        let vector = [0, 1, sides + offset];
        let (normal, triangle) = oriented_plane(&vertices, &vector, config.orientation);
        normals.push(normal);
        triangle.into_iter().for_each(|index| indices.push(i[index]));
        let vector = [0, sides, sides + 1];
        let (normal, triangle) = oriented_plane(&vertices, &vector, config.orientation);
        normals.push(normal);
        triangle.into_iter().for_each(|index| indices.push(i[index]));
        for vertex in 2..vertices.len() - 2 {
            let offset: usize = (sides.is_multiple_of(2) != vertex.is_multiple_of(2)).into();
            let vector = [vertex - 2, vertex, sides + offset];
            let (normal, triangle) = oriented_plane(&vertices, &vector, config.orientation);
            normals.push(normal);
            triangle.into_iter().for_each(|index| indices.push(i[index]));
        }
        let vector = [vertices.len() - 4, vertices.len() - 3, sides + offset];
        let (normal, triangle) = oriented_plane(&vertices, &vector, config.orientation);
        normals.push(normal);
        triangle.into_iter().for_each(|index| indices.push(i[index]));
        let vector = [vertices.len() - 3 - offset, sides, sides + 1];
        let (normal, triangle) = oriented_plane(&vertices, &vector, config.orientation);
        normals.push(normal);
        triangle.into_iter().for_each(|index| indices.push(i[index]));

        if config.generate_normals {
            Shape::with_normals(vertices, normals, indices)
        } else {
            Shape::without_normals(vertices, indices)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{Wedge, Shape, Shaper};

    use super::super::{
        linear_algebra::{dot, magnitude_squared, vector},
        unit_test::epsilon_error,
    };

    fn make_shape(size: u16) -> Shape<f64, u16> {
        Wedge::new(size).shape(Default::default()).expect("Panics occur before this call")
    }

    #[test]
    fn u8_max_sides() {
        let _: Shape<f32, u8> = Wedge::new(254).shape(Default::default()).unwrap();
    }

    #[test]
    #[should_panic]
    fn u8_overflow() {
        let _: Shape<f32, u8> = Wedge::new(255).shape(Default::default()).expect("ShapingError :");
    }

    #[test]
    fn u16_min_sides() {
        make_shape(255);
    }

    #[test]
    fn u16_max_sides() {
        make_shape(u16::MAX-1);
    }

    #[test]
    #[should_panic]
    fn u16_overflow() {
        let _: Shape<f32, u16> = Wedge::new(u16::MAX).shape(Default::default()).expect("ShapingError :");
    }

    #[test]
    fn right_apices_dot() {
        let shape = make_shape(4);
        let vertices = shape.vertices();

        let a = vertices[0];
        let b = vertices[vertices.len() - 4];
        epsilon_error(dot(a, b));

        let a = vertices[1];
        let b = vertices[vertices.len() - 3];
        epsilon_error(dot(a, b));
    }

    #[test]
    fn right_apices_pythagoras() {
        let shape = make_shape(u16::MAX - 1);
        let vertices = shape.vertices();

        let a = vertices[0];
        let b = vertices[vertices.len() - 4];
        let c = vertices[vertices.len() - 2];
        epsilon_error(
            magnitude_squared(vector(b, a)) - magnitude_squared(vector(b, c)) - magnitude_squared(vector(c, a))
        );

        let a = vertices[1];
        let b = vertices[vertices.len() - 3];
        let c = vertices[vertices.len() - 1];
        epsilon_error(
            magnitude_squared(vector(b, a)) - magnitude_squared(vector(b, c)) - magnitude_squared(vector(c, a))
        );
    }
}


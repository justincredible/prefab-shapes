use std::ops::{AddAssign, SubAssign};

use num_traits::{cast, Float, FloatConst, NumCast, Unsigned, zero};

use crate::polygon::Polygon;
use crate::prefab::polygonal::{Polygonal, PolygonalSides};
use crate::shapes::{Configuration, Shape, Shaper, ShapingError};
use super::linear_algebra::oriented_plane;

/// Right<sup>2</sup> pyramids with regular bases.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct Pyramid(Polygon);

impl Pyramid {
    /// Create a pyramid with `sides` base.
    ///
    /// # Panics
    ///
    /// May panic if `sides` is less than three.
    pub fn new(sides: u16) -> Self {
        Self(Polygon::new(sides))
    }

    /// Convert a [`Polygon`] into a pyramid.
    pub fn from_polygon(polygon: Polygon) -> Self {
        Self(polygon)
    }
}

impl Polygonal for Pyramid {
    fn sides(&self) -> PolygonalSides {
        self.0.sides
    }
}

impl<C, I> Shaper<C, I> for Pyramid
where
    C: Float + FloatConst + SubAssign,
    I: AddAssign + Copy + NumCast + Unsigned,
{
    fn shape(&self, config: Configuration) -> Result<Shape<C, I>, ShapingError> {
        let right_left = !self.left_right_front_facing(config.orientation);
        let mut vertices = self.vertices(right_left);
        let f0 = zero();
        let f1 = C::one();
        let apex = self.radius::<C>() * if config.orientation.is_left() { -f1 } else { f1 };
        vertices.push([f0, f0, apex]);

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

        let vector = [0, 1, sides];
        let (normal, triangle) = oriented_plane(&vertices, &vector, config.orientation);
        normals.push(normal);
        triangle.into_iter().for_each(|index| indices.push(i[index]));
        for vertex in 2..vertices.len() - 1 {
            let vector = [vertex - 2, vertex, sides];
            let (normal, triangle) = oriented_plane(&vertices, &vector, config.orientation);
            normals.push(normal);
            triangle.into_iter().for_each(|index| indices.push(i[index]));
        }
        let vector = [vertices.len() - 3, vertices.len() - 2, sides];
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
    use super::{Pyramid, Shape, Shaper};

    use super::super::{
        linear_algebra::{dot, magnitude_diff},
        unit_test::{distance_neighbour, epsilon_error},
    };

    fn make_shape(size: u16) -> Shape<f64, u16> {
        Pyramid::new(size).shape(Default::default()).expect("Panics occur before this call")
    }

    #[test]
    fn u8_max_sides() {
        let _: Shape<f32, u8> = Pyramid::new(255).shape(Default::default()).unwrap();
    }

    #[test]
    #[should_panic]
    fn u8_overflow() {
        let _: Shape<f32, u8> = Pyramid::new(256).shape(Default::default()).expect("ShapingError :");
    }

    #[test]
    fn u16_min_sides() {
        make_shape(256);
    }

    #[test]
    fn u16_max_sides() {
        make_shape(u16::MAX);
    }

    #[test]
    fn right_center_odd_lowest() {
        let shape = make_shape(3);
        let vertices = shape.vertices();
        let distance = magnitude_diff(vertices[0], vertices[vertices.len() - 1]);

        for index in 1..vertices.len() - 1 {
            distance_neighbour(distance, vertices, index, vertices.len() - 1);
        }
    }

    #[test]
    fn right_center_even_lowest() {
        let shape = make_shape(4);
        let vertices = shape.vertices();
        let distance = magnitude_diff(vertices[0], vertices[vertices.len() - 1]);

        for index in 1..vertices.len() - 1 {
            distance_neighbour(distance, vertices, index, vertices.len() - 1);
        }
    }

    #[test]
    fn right_center_odd_higher() {
        let shape = make_shape(17);
        let vertices = shape.vertices();
        let distance = magnitude_diff(vertices[0], vertices[vertices.len() - 1]);

        for index in 1..vertices.len() - 1 {
            distance_neighbour(distance, vertices, index, vertices.len() - 1);
        }
    }

    #[test]
    fn right_center_even_higher() {
        let shape = make_shape(16);
        let vertices = shape.vertices();
        let distance = magnitude_diff(vertices[0], vertices[vertices.len() - 1]);

        for index in 1..vertices.len() - 1 {
            distance_neighbour(distance, vertices, index, vertices.len() - 1);
        }
    }

    #[test]
    fn right_center_error_total_odd() {
        let shape = make_shape(81);
        let vertices = shape.vertices();
        let distance = magnitude_diff(vertices[0], vertices[vertices.len() - 1]);

        let mut error = 0.;
        for i in 1..vertices.len() - 1 {
            error += distance - magnitude_diff(vertices[i], vertices[vertices.len() - 1]);
        }

        epsilon_error(error);
    }

    #[test]
    fn right_center_error_total_even() {
        let shape = make_shape(82);
        let vertices = shape.vertices();
        let distance = magnitude_diff(vertices[0], vertices[vertices.len() - 1]);

        let mut error = 0.;
        for i in 1..vertices.len() - 1 {
            error += distance - magnitude_diff(vertices[i], vertices[vertices.len() - 1]);
        }

        epsilon_error(error);
    }

    #[test]
    fn right_diameter_lowest_odd() {
        let shape = make_shape(3);
        let vertices = shape.vertices();

        for i in 0..vertices.len() / 2 {
            let a = vertices[i];
            let b = vertices[vertices.len() - 1];
            epsilon_error(dot(a, b));
        }
    }

    #[test]
    fn right_diameter_lowest_even() {
        let shape = make_shape(4);
        let vertices = shape.vertices();

        for i in 0..vertices.len() / 2 {
            let a = vertices[i];
            let b = vertices[vertices.len() - 1];
            epsilon_error(dot(a, b));
        }
    }

    #[test]
    fn right_diameter_highest_odd() {
        let shape = make_shape(u16::MAX);
        let vertices = shape.vertices();

        for i in 0..vertices.len() / 2 {
            let a = vertices[i];
            let b = vertices[vertices.len() - 1];
            epsilon_error(dot(a, b));
        }
    }

    #[test]
    fn right_diameter_highest_even() {
        let shape = make_shape(u16::MAX - 1);
        let vertices = shape.vertices();

        for i in 0..vertices.len() / 2 {
            let a = vertices[i];
            let b = vertices[vertices.len() - 1];
            epsilon_error(dot(a, b));
        }
    }
}

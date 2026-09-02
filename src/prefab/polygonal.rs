use std::ops::AddAssign;

use num_traits::{cast, Float, FloatConst, one, NumCast, Unsigned, zero};

use crate::shapes::configuration::Orientation;

pub(super) type PolygonalSides = u16;

/// Represents shapes with arbitrary regular, unit length polygonal faces.
///
/// # Panics
///
/// May panic if `PolygonalSides` cannot be fully cast to coordinate type.
pub(super) trait Polygonal<C, I>
where
    C: Float + FloatConst,
    I: AddAssign + Copy + NumCast + Unsigned,
{
    /// Number of sides of the polygon.
    fn sides(&self) -> PolygonalSides;

    /// Interior angle at the vertex.
    #[allow(unused)]
    fn interior_angle(&self) -> C {
        let sides = cast::<_, C>(self.sides()).unwrap();
        let sides_less_two = sides - C::one() - one();

        C::PI() * sides_less_two / sides
    }

    /// Exterior angle at the vertex.
    /// Also the center angle between two adjacent vertices.
    fn exterior_angle(&self) -> C {
        let sides = cast::<_, C>(self.sides()).unwrap();

        C::TAU() / sides
    }

    /// Half exterior angle at the vertex.
    fn half_exterior_angle(&self) -> C {
        let sides = cast::<_, C>(self.sides()).unwrap();

        C::PI() / sides
    }

    /// Radius of the polygonal face with unit length edges.
    fn radius(&self) -> C {
        self.half_exterior_angle().cos() / self.exterior_angle().sin()
    }

    /// Distance between center and midpoint of an edge.
    fn perpendicular_bisector(&self) -> C {
        self.radius() * self.half_exterior_angle().cos()
    }

    /// Height is the difference between an edge's midpoint
    /// and the furthest perpendicular point within the polygon.
    #[allow(unused)]
    fn height(&self) -> C {
        if self.sides().is_multiple_of(2) {
            self.perpendicular_bisector() * (C::one() + one())
        } else {
            self.perpendicular_bisector() + self.radius()
        }
    }

    /// Width is the greatest distance between two vertices
    /// that is parallel to an edge.
    #[allow(unused)]
    fn width(&self) -> C {
        if self.sides().is_multiple_of(4) {
            self.height()
        } else if self.sides().is_multiple_of(2) {
            self.radius() * (C::one() + one())
        } else {
            let radius = self.radius();
            let radius2 = radius * radius;
            let angle = cast::<_, C>(self.sides() / 2).unwrap() * self.exterior_angle();

            ((radius2 + radius2) * (C::one() - angle.cos())).sqrt()
        }
    }

    /// Half of the width.
    fn half_width(&self) -> C {
        if self.sides().is_multiple_of(4) {
            self.perpendicular_bisector()
        } else if self.sides().is_multiple_of(2) {
            self.radius()
        } else {
            let angle = cast::<_, C>(self.sides() / 2).unwrap() * self.half_exterior_angle();

            self.radius() * angle.sin()
        }
    }

    /// Middle is the distance between the center and a width line.
    fn middle(&self) -> C {
        if self.sides().is_multiple_of(2) {
            zero()
        } else {
            let angle = cast::<_, C>(self.sides() / 2).unwrap() * self.half_exterior_angle();

            self.radius() * angle.cos()
        }
    }

    /// Cartesian coordinates of the polygon's vertices.
    /// Vertices are in triangle strip order for the polygon,
    /// which may not be correct for implementors.
    fn vertices(&self, left_right: bool) -> Vec<[C; 3]> {
        let mut vertices = Vec::with_capacity(self.sides().into());
        let odd = !self.sides().is_multiple_of(2);
        if odd {
            vertices.push([zero(), self.radius(), zero()]);
        };

        let first = if left_right { -C::one() } else { one() };

        let half = self.half_exterior_angle();
        let angle = self.exterior_angle();
        for step in 0 .. self.sides() / 2 {
            let value = if odd {
                angle * cast::<_, C>(step+1).unwrap()
            } else {
                half + angle * cast::<_, C>(step).unwrap()
            };
            let mut point = [
                self.radius() * first * value.sin(),
                self.radius() * value.cos(),
                // Consumers are responsible for centering with respect to depth.
                zero(),
            ];
            vertices.push(point);
            point[0] = -point[0];
            vertices.push(point);
        }

        vertices
    }

    /// Index list of triangles that cover the polygonal face.
    fn indices(&self) -> Vec<I> {
        let mut indices = Vec::with_capacity(3 * (self.sides() as usize - 2));

        let mut a = zero();
        let mut b = I::one();
        let mut c = b;
        let inc = b;

        for i in 0..self.sides()-2 {
            c += inc;

            indices.push(a);
            indices.push(b);
            indices.push(c);

            if i.is_multiple_of(2) {
                a = c;
            } else {
                b = c;
            }
        }

        indices
    }

    /// Determines if left-right vertex order is front facing.
    fn left_right_front_facing(&self, orientation: Orientation) -> bool {
        let odd = !self.sides().is_multiple_of(2);

        odd && orientation.is_ccw() || !odd && orientation.is_cw()
    }
}

#[cfg(test)]
mod tests {
    use num_traits::{Float, ToPrimitive};

    use super::Polygonal;
    use crate::{polygon::Polygon, Shape, Shaper};

    use super::super::{
        linear_algebra::magnitude_diff,
        unit_test::{distance_neighbour, epsilon_error},
    };

    type Real = f64;
    type Index = u16;

    fn make_shape(size: u16) -> Shape<Real, Index> {
        Polygon::new(size).shape(Default::default()).expect("Panics occur before this call")
    }

    #[test]
    fn side_length_odd() {
        let shape = make_shape(11);
        let vertices = shape.vertices();

        distance_neighbour(1., vertices, 1, 0);
        for i in 2..vertices.len() {
            distance_neighbour(1., vertices, i, i-2);
        }
        distance_neighbour(1., vertices, vertices.len()-1, vertices.len()-2);
    }

    #[test]
    fn error_total_odd() {
        let shape = make_shape(u16::MAX - 2);
        let vertices = shape.vertices();

        let mut error = 0.;
        error += 1. - magnitude_diff(vertices[1], vertices[0]);
        for i in 2..vertices.len() {
            error += 1. - magnitude_diff(vertices[i], vertices[i-2]);
        }
        error += 1. - magnitude_diff(vertices[vertices.len()-1], vertices[vertices.len()-2]);

        epsilon_error(error);
    }

    #[test]
    fn side_length_even() {
        let shape = make_shape(10);
        let vertices = shape.vertices();

        distance_neighbour(1., vertices, 1, 0);
        for i in 2..vertices.len() {
            distance_neighbour(1., vertices, i, i-2);
        }
        distance_neighbour(1., vertices, vertices.len()-1, vertices.len()-2);
    }

    #[test]
    fn error_total_even() {
        let shape = make_shape(u16::MAX - 9);
        let vertices = shape.vertices();

        let mut error = 0.;
        error += 1. - magnitude_diff(vertices[1], vertices[0]);
        for i in 2..vertices.len() {
            error += 1. - magnitude_diff(vertices[i], vertices[i-2]);
        }
        error += 1. - magnitude_diff(vertices[vertices.len()-1], vertices[vertices.len()-2]);

        epsilon_error(error);
    }

    #[test]
    fn height_min_odd() {
        let polygon = Polygon::new(3);
        let vertices = Polygonal::<Real, Index>::vertices(&polygon, true);
        let height = Polygonal::<Real, Index>::height(&polygon);

        epsilon_error(height - (vertices[0][1] - vertices[vertices.len() - 1][1]));
    }

    #[test]
    fn height_min_even() {
        let polygon = Polygon::new(4);
        let vertices = Polygonal::<Real, Index>::vertices(&polygon, true);
        let height = Polygonal::<Real, Index>::height(&polygon);

        epsilon_error(height - (vertices[0][1] - vertices[vertices.len() - 1][1]));
    }

    #[test]
    fn height_max_odd() {
        let polygon = Polygon::new(u16::MAX);
        let vertices = Polygonal::<Real, Index>::vertices(&polygon, true);
        let height = Polygonal::<Real, Index>::height(&polygon);

        epsilon_error(height - (vertices[0][1] - vertices[vertices.len() - 1][1]));
    }

    #[test]
    fn height_max_even() {
        let polygon = Polygon::new(u16::MAX - 1);
        let vertices = Polygonal::<Real, Index>::vertices(&polygon, true);
        let height = Polygonal::<Real, Index>::height(&polygon);

        epsilon_error(height - (vertices[0][1] - vertices[vertices.len() - 1][1]));
    }

    #[test]
    fn width_min_odd_plus() {
        let polygon = Polygon::new(3);
        let vertices = Polygonal::<Real, Index>::vertices(&polygon, true);
        let width = Polygonal::<Real, Index>::width(&polygon);

        epsilon_error(width - (vertices[1][0] - vertices[2][0]).abs());
    }

    #[test]
    fn width_min_even_plus() {
        let polygon = Polygon::new(4);
        let vertices = Polygonal::<Real, Index>::vertices(&polygon, true);
        let width = Polygonal::<Real, Index>::width(&polygon);

        epsilon_error(width - (vertices[2][0] - vertices[3][0]).abs());
    }

    #[test]
    fn width_min_odd_minus() {
        let polygon = Polygon::new(5);
        let vertices = Polygonal::<Real, Index>::vertices(&polygon, true);
        let width = Polygonal::<Real, Index>::width(&polygon);

        epsilon_error(width - (vertices[1][0] - vertices[2][0]).abs());
    }

    #[test]
    fn width_min_even_minus() {
        let polygon = Polygon::new(6);
        let vertices = Polygonal::<Real, Index>::vertices(&polygon, true);
        let width = Polygonal::<Real, Index>::width(&polygon);

        epsilon_error(width - (vertices[2][0] - vertices[3][0]).abs());
    }

    #[test]
    fn width_max_odd_plus() {
        let polygon = Polygon::new(u16::MAX);
        let vertices = Polygonal::<Real, Index>::vertices(&polygon, true);
        let width = Polygonal::<Real, Index>::width(&polygon);
        let vertex = Polygonal::<Real, Index>::sides(&polygon).to_usize().unwrap() / 2;

        epsilon_error(width - (vertices[vertex][0] - vertices[vertex + 1][0]).abs());
    }

    #[test]
    fn width_max_even_plus() {
        let polygon = Polygon::new(u16::MAX - 7);
        let vertices = Polygonal::<Real, Index>::vertices(&polygon, true);
        let width = Polygonal::<Real, Index>::width(&polygon);
        let vertex = Polygonal::<Real, Index>::sides(&polygon).to_usize().unwrap() / 2;

        epsilon_error(width - (vertices[vertex][0] - vertices[vertex + 1][0]).abs());
    }

    #[test]
    fn width_max_odd_minus() {
        let polygon = Polygon::new(u16::MAX - 2);
        let vertices = Polygonal::<Real, Index>::vertices(&polygon, true);
        let width = Polygonal::<Real, Index>::width(&polygon);
        let vertex = Polygonal::<Real, Index>::sides(&polygon).to_usize().unwrap() / 2;

        epsilon_error(width - (vertices[vertex - 1][0] - vertices[vertex][0]).abs());
    }

    #[test]
    fn width_max_even_minus() {
        let polygon = Polygon::new(u16::MAX - 1);
        let vertices = Polygonal::<Real, Index>::vertices(&polygon, true);
        let width = Polygonal::<Real, Index>::width(&polygon);
        let vertex = Polygonal::<Real, Index>::sides(&polygon).to_usize().unwrap() / 2;

        epsilon_error(width - (vertices[vertex - 1][0] - vertices[vertex][0]).abs());
    }

    #[test]
    fn half_width() {
        let mut pass = 0;
        let mut fail = 0;
        for sides in 3 ..= u16::MAX {
            let polygon = Polygon::new(sides);
            let width = Polygonal::<Real, Index>::width(&polygon);
            let half_width = Polygonal::<Real, Index>::half_width(&polygon);
            if half_width - width / 2. <= Real::epsilon() {
                pass += 1;
            } else {
                fail += 1;
            }
        }
        assert!(pass / 17 > fail);
    }

    #[test]
    fn half_angle() {
        let mut pass = 0;
        let mut fail = 0;
        for sides in 3 ..= u16::MAX {
            let polygon = Polygon::new(sides);
            let angle = Polygonal::<Real, Index>::exterior_angle(&polygon);
            let half_angle = Polygonal::<Real, Index>::half_exterior_angle(&polygon);
            if half_angle - angle / 2. <= Real::epsilon() {
                pass += 1;
            } else {
                fail += 1;
            }
        }
        assert!(pass / 19 > fail);
    }

    #[test]
    fn width_middle_pythagoras() {
        let mut pass = 0;
        let mut fail = 0;
        for sides in 1 ..= u16::MAX / 2 {
            let polygon = Polygon::new(2 * sides + 1);
            let radius = Polygonal::<Real, Index>::radius(&polygon);
            let width = Polygonal::<Real, Index>::half_width(&polygon);
            let middle = Polygonal::<Real, Index>::middle(&polygon);
            if radius - (width * width + middle * middle).sqrt() <= Real::epsilon() {
                pass += 1;
            } else {
                fail += 1;
            }
        }
        assert!(pass / 7 > fail);
    }
}

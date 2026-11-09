use std::ops::AddAssign;

use num_traits::{cast, Float, FloatConst, NumCast, Unsigned, zero};

use crate::shapes::configuration::Orientation;

pub(super) type PolygonalSides = u16;

/// Represents shapes with arbitrary regular, unit length polygonal faces.
///
/// # Panics
///
/// May panic if `PolygonalSides` cannot be fully cast to coordinate type.
pub(super) trait Polygonal {
    /// Number of sides of the polygon.
    fn sides(&self) -> PolygonalSides;

    /// Interior angle at the vertex.
    #[allow(unused)]
    fn interior_angle<C>(&self) -> C
    where C: Float + FloatConst {
        let f1 = C::one();
        let sides = cast::<_, C>(self.sides()).unwrap();
        let sides_less_two = sides - f1 - f1;

        C::PI() * sides_less_two / sides
    }

    /// Exterior angle at the vertex.
    /// Also the center angle between two adjacent vertices.
    fn exterior_angle<C>(&self) -> C
    where C: Float + FloatConst {
        let sides = cast::<_, C>(self.sides()).unwrap();

        C::TAU() / sides
    }

    /// Half exterior angle at the vertex.
    fn half_exterior_angle<C>(&self) -> C
    where C: Float + FloatConst {
        let sides = cast::<_, C>(self.sides()).unwrap();

        C::PI() / sides
    }

    /// Radius of the polygonal face with unit length edges.
    fn radius<C>(&self) -> C
    where C: Float + FloatConst {
        //self.half_exterior_angle::<C>().cos() / self.exterior_angle::<C>().sin()
        let angle = self.exterior_angle::<C>();

        (cast::<_, C>(0.5).unwrap() * (C::one() + angle.cos())).sqrt() / angle.sin()
    }

    /// Distance between center and midpoint of an edge.
    fn perpendicular_bisector<C>(&self) -> C
    where C: Float + FloatConst {
        //self.radius::<C>() * self.half_exterior_angle::<C>().cos()
        cast::<_, C>(0.5).unwrap() / self.half_exterior_angle::<C>().tan()
    }

    /// Height is the difference between an edge's midpoint
    /// and the furthest perpendicular point within the polygon.
    #[allow(unused)]
    fn height<C>(&self) -> C
    where C: Float + FloatConst {
        if self.sides().is_multiple_of(2) {
            self.perpendicular_bisector::<C>() + self.perpendicular_bisector()
        } else {
            self.perpendicular_bisector::<C>() + self.radius::<C>()
        }
    }

    /// Width is the greatest distance between two vertices
    /// that is parallel to an edge.
    #[allow(unused)]
    fn width<C>(&self) -> C
    where C: Float + FloatConst {
        if self.sides().is_multiple_of(4) {
            self.height::<C>()
        } else if self.sides().is_multiple_of(2) {
            self.radius::<C>() + self.radius()
        } else {
            let radius = self.radius::<C>();
            let radius2 = radius * radius;
            let angle = cast::<_, C>(self.sides() / 2).unwrap() * self.exterior_angle::<C>();

            ((radius2 + radius2) * (C::one() - angle.cos())).sqrt()
        }
    }

    /// Half of the width.
    fn half_width<C>(&self) -> C
    where C: Float + FloatConst {
        if self.sides().is_multiple_of(4) {
            self.perpendicular_bisector::<C>()
        } else if self.sides().is_multiple_of(2) {
            self.radius::<C>()
        } else {
            let angle = cast::<_, C>(self.sides() / 2).unwrap() * self.half_exterior_angle::<C>();

            self.radius::<C>() * angle.sin()
        }
    }

    /// Middle is the distance between the center and a width line.
    fn middle<C>(&self) -> C
    where C: Float + FloatConst {
        if self.sides().is_multiple_of(2) {
            zero()
        } else {
            let angle = cast::<_, C>(self.sides() / 2).unwrap() * self.half_exterior_angle::<C>();

            self.radius::<C>() * angle.cos()
        }
    }

    /// Cartesian coordinates of the polygon's vertices.
    /// Vertices are in triangle strip order for the polygon,
    /// which may not be correct for implementors.
    fn vertices<C>(&self, left_right: bool) -> Vec<[C; 3]>
    where C: Float + FloatConst {
        let mut vertices = Vec::with_capacity(self.sides().into());
        let f0 = zero();
        let f1 = C::one();
        let odd = !self.sides().is_multiple_of(2);
        if odd {
            vertices.push([f0, self.radius(), f0]);
        };

        let first = if left_right { -f1 } else { f1 };

        let half = self.half_exterior_angle::<C>();
        let angle = self.exterior_angle::<C>();
        for step in 0 .. self.sides() / 2 {
            let value = if odd {
                angle * cast::<_, C>(step+1).unwrap()
            } else {
                half + angle * cast::<_, C>(step).unwrap()
            };
            let mut point = [
                self.radius::<C>() * first * value.sin(),
                self.radius::<C>() * value.cos(),
                // Consumers are responsible for centering with respect to depth.
                f0,
            ];
            vertices.push(point);
            point[0] = -point[0];
            vertices.push(point);
        }

        vertices
    }

    /// Index list of triangles that cover the polygonal face.
    fn indices<I>(&self) -> Vec<I>
    where I: AddAssign + Copy + NumCast + Unsigned {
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
    use num_traits::{Float, FloatConst, ToPrimitive};

    use super::Polygonal;
    use crate::{polygon::Polygon, Shape, Shaper};

    use super::super::{
        linear_algebra::magnitude_diff,
        unit_test::{distance_neighbour, epsilon_error},
    };

    type Real = f64;
    type Index = u16;

    #[allow(clippy::approx_constant)]
    const PHI: Real = 1.618_033_988_749_895;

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
        let shape = make_shape(19);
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
        let shape = make_shape(14);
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
        let vertices = polygon.vertices::<Real>(true);
        let height: Real = polygon.height();

        epsilon_error(height - (vertices[0][1] - vertices[vertices.len() - 1][1]));
    }

    #[test]
    fn height_min_even() {
        let polygon = Polygon::new(4);
        let vertices = polygon.vertices::<Real>(true);
        let height: Real = polygon.height();

        epsilon_error(height - (vertices[0][1] - vertices[vertices.len() - 1][1]));
    }

    #[test]
    fn height_max_odd() {
        let polygon = Polygon::new(u16::MAX);
        let vertices = polygon.vertices::<Real>(true);
        let height: Real = polygon.height();

        epsilon_error(height - (vertices[0][1] - vertices[vertices.len() - 1][1]));
    }

    #[test]
    fn height_max_even() {
        let polygon = Polygon::new(u16::MAX - 1);
        let vertices = polygon.vertices::<Real>(true);
        let height: Real = polygon.height();

        epsilon_error(height - (vertices[0][1] - vertices[vertices.len() - 1][1]));
    }

    #[test]
    fn width_min_odd_plus() {
        let polygon = Polygon::new(3);
        let vertices = polygon.vertices::<Real>(true);
        let width: Real = polygon.width();

        epsilon_error(width - (vertices[1][0] - vertices[2][0]).abs());
    }

    #[test]
    fn width_min_even_plus() {
        let polygon = Polygon::new(4);
        let vertices = polygon.vertices::<Real>(true);
        let width: Real = polygon.width();

        epsilon_error(width - (vertices[2][0] - vertices[3][0]).abs());
    }

    #[test]
    fn width_min_odd_minus() {
        let polygon = Polygon::new(5);
        let vertices = polygon.vertices::<Real>(true);
        let width: Real = polygon.width();

        epsilon_error(width - (vertices[1][0] - vertices[2][0]).abs());
    }

    #[test]
    fn width_min_even_minus() {
        let polygon = Polygon::new(6);
        let vertices = polygon.vertices::<Real>(true);
        let width: Real = polygon.width();

        epsilon_error(width - (vertices[2][0] - vertices[3][0]).abs());
    }

    #[test]
    fn width_max_odd_plus() {
        let polygon = Polygon::new(u16::MAX);
        let vertices = polygon.vertices::<Real>(true);
        let width: Real = polygon.width();
        let vertex = polygon.sides().to_usize().unwrap() / 2;

        epsilon_error(width - (vertices[vertex][0] - vertices[vertex + 1][0]).abs());
    }

    #[test]
    fn width_max_even_plus() {
        let polygon = Polygon::new(u16::MAX - 7);
        let vertices = polygon.vertices::<Real>(true);
        let width: Real = polygon.width();
        let vertex = polygon.sides().to_usize().unwrap() / 2;

        epsilon_error(width - (vertices[vertex][0] - vertices[vertex + 1][0]).abs());
    }

    #[test]
    fn width_max_odd_minus() {
        let polygon = Polygon::new(u16::MAX - 6);
        let vertices = polygon.vertices::<Real>(true);
        let width: Real = polygon.width();
        let vertex = polygon.sides().to_usize().unwrap() / 2;

        epsilon_error(width - (vertices[vertex - 1][0] - vertices[vertex][0]).abs());
    }

    #[test]
    fn width_max_even_minus() {
        let polygon = Polygon::new(u16::MAX - 1);
        let vertices = polygon.vertices::<Real>(true);
        let width: Real = polygon.width();
        let vertex = polygon.sides().to_usize().unwrap() / 2;

        epsilon_error(width - (vertices[vertex - 1][0] - vertices[vertex][0]).abs());
    }

    #[test]
    fn half_width() {
        let mut pass = 0;
        let mut fail = 0;
        for sides in 3 ..= u16::MAX {
            let polygon = Polygon::new(sides);
            let width: Real = polygon.width();
            let half_width: Real = polygon.half_width();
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
            let angle: Real = polygon.exterior_angle();
            let half_angle: Real = polygon.half_exterior_angle();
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
            let radius: Real = polygon.radius();
            let width: Real = polygon.half_width();
            let middle: Real = polygon.middle();
            if radius - (width * width + middle * middle).sqrt() <= Real::epsilon() {
                pass += 1;
            } else {
                fail += 1;
            }
        }
        assert!(pass / 7 > fail);
    }

    #[test]
    fn triangle_radius() {
        epsilon_error(1. / Real::sqrt(3.) - Polygon::new(3).radius::<Real>());
    }

    #[test]
    fn triangle_perpendicular_bisector() {
        epsilon_error(1. / Real::sqrt(12.) - Polygon::new(3).perpendicular_bisector::<Real>());
    }

    #[test]
    fn triangle_width() {
        epsilon_error(1. - Polygon::new(3).width::<Real>());
    }

    #[test]
    fn square_radius() {
        epsilon_error(1. / Real::sqrt(2.) - Polygon::new(4).radius::<Real>());
    }

    #[test]
    fn square_perpendicular_bisector() {
        epsilon_error(0.5 - Polygon::new(4).perpendicular_bisector::<Real>());
    }

    #[test]
    fn square_width() {
        epsilon_error(1. - Polygon::new(4).width::<Real>());
    }

    #[test]
    fn pentagon_radius() {
        let radius = (PHI + 1.) / (4. * PHI + 3.).sqrt();
        epsilon_error(radius - Polygon::new(5).radius::<Real>());
    }

    #[test]
    fn pentagon_perpendicular_bisector() {
        let bisector = (PHI + PHI + 1.) / 2. / (4. * PHI + 3.).sqrt();
        epsilon_error(bisector - Polygon::new(5).perpendicular_bisector::<Real>());
    }

    #[test]
    fn pentagon_width() {
        epsilon_error(PHI - Polygon::new(5).width::<Real>());
    }

    #[test]
    fn hexagon_radius() {
        epsilon_error(1. - Polygon::new(6).radius::<Real>());
    }

    #[test]
    fn hexagon_perpendicular_bisector() {
        epsilon_error(0.5 * Real::sqrt(3.) - Polygon::new(6).perpendicular_bisector::<Real>());
    }

    #[test]
    fn hexagon_width() {
        epsilon_error(2. - Polygon::new(6).width::<Real>());
    }

    #[test]
    fn heptagon_radius() {
        let first_angle = 5. / 7. * Real::PI();
        let first_chord2 = 2. - 2. * first_angle.cos();
        let second_angle = 2. / 7. * Real::TAU();
        let second_chord2 = 1. + first_chord2 - 2. * first_chord2.sqrt() * second_angle.cos();
        let height = (second_chord2 - 0.25).sqrt();
        epsilon_error(0.5 * height + 0.125 / height - Polygon::new(7).radius::<Real>());
    }

    #[test]
    fn heptagon_perpendicular_bisector() {
        let first_angle = 5. / 7. * Real::PI();
        let first_chord2 = 2. - 2. * first_angle.cos();
        let second_angle = 2. / 7. * Real::TAU();
        let second_chord2 = 1. + first_chord2 - 2. * first_chord2.sqrt() * second_angle.cos();
        let height = (second_chord2 - 0.25).sqrt();
        epsilon_error(0.5 * height - 0.125 / height - Polygon::new(7).perpendicular_bisector::<Real>());
    }

    #[test]
    fn heptagon_width() {
        let width = 1. + 2. * (Real::TAU() / 7.).cos();
        epsilon_error(width - Polygon::new(7).width::<Real>());
    }

    #[test]
    fn octagon_radius() {
        epsilon_error((1. + Real::sqrt(0.5)).sqrt() - Polygon::new(8).radius::<Real>());
    }

    #[test]
    fn octagon_perpendicular_bisector() {
        epsilon_error(0.5 + Real::sqrt(0.5) - Polygon::new(8).perpendicular_bisector::<Real>());
    }

    #[test]
    fn octagon_width() {
        epsilon_error(1. + Real::sqrt(2.) - Polygon::new(8).width::<Real>());
    }

    #[test]
    fn nonagon_radius() {
        epsilon_error(0.5 / (Real::PI() / 9.).sin() - Polygon::new(9).radius::<Real>());
    }

    #[test]
    fn nonagon_perpendicular_bisector() {
        epsilon_error(0.5 / (Real::PI() / 9.).tan() - Polygon::new(9).perpendicular_bisector::<Real>());
    }

    #[test]
    fn nonagon_width() {
        let width = 1. + 2. * (Real::TAU() / 9.).cos() + 2. * (2. * Real::TAU() / 9.).cos();
        epsilon_error(width - Polygon::new(9).width::<Real>());
    }

    #[test]
    fn decagon_radius() {
        epsilon_error(PHI - Polygon::new(10).radius::<Real>());
    }

    #[test]
    fn decagon_perpendicular_bisector() {
        epsilon_error(0.5 * (5. + 2. * Real::sqrt(5.)).sqrt() - Polygon::new(10).perpendicular_bisector::<Real>());
    }

    #[test]
    fn decagon_width() {
        epsilon_error(PHI + PHI - Polygon::new(10).width::<Real>() - Real::epsilon());
    }

    #[test]
    fn undecagon_radius() {
        epsilon_error(0.5 / (Real::PI() / 11.).sin() - Polygon::new(11).radius::<Real>());
    }

    #[test]
    fn undecagon_perpendicular_bisector() {
        epsilon_error(0.5 / (Real::PI() / 11.).tan() - Polygon::new(11).perpendicular_bisector::<Real>());
    }

    #[test]
    fn undecagon_width() {
        epsilon_error((Real::PI() / 22.).cos() / (Real::PI() / 11.).sin() - Polygon::new(11).width::<Real>());
    }

    #[test]
    fn dodecagon_radius() {
        epsilon_error((2. + Real::sqrt(3.)).sqrt() - Polygon::new(12).radius::<Real>());
    }

    #[test]
    fn dodecagon_perpendicular_bisector() {
        epsilon_error(1. + 0.5 * Real::sqrt(3.) - Polygon::new(12).perpendicular_bisector::<Real>());
    }

    #[test]
    fn dodecagon_width() {
        epsilon_error(2. + Real::sqrt(3.) - Polygon::new(12).width::<Real>() + Real::epsilon());
    }

    #[test]
    fn tridecagon_radius() {
        epsilon_error(0.5 / (Real::PI() / 13.).sin() - Polygon::new(13).radius::<Real>());
    }

    #[test]
    fn tridecagon_perpendicular_bisector() {
        epsilon_error(0.5 / (Real::PI() / 13.).tan() - Polygon::new(13).perpendicular_bisector::<Real>());
    }

    #[test]
    fn tridecagon_width() {
        epsilon_error((Real::PI() / 26.).cos() / (Real::PI() / 13.).sin() - Polygon::new(13).width::<Real>());
    }
}

use num_traits::{cast, Float, FloatConst, zero};

use crate::prefab::{
    polygon::Polygon,
    polygonal::Polygonal,
    polyhedral::Polyhedral,
};

/// All possible Archimedean solids.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum ArchimedeanSolid {
    TruncatedTetrahedron,
}

impl Polyhedral for ArchimedeanSolid {
    fn vertices<C>(&self) -> Vec<[C; 3]>
    where C: Float + FloatConst
    {
        match self {
            Self::TruncatedTetrahedron => {
                let f0 = zero();
                let f1 = C::one();
                let fh = cast::<_, C>(0.5).unwrap();
                let triangle = Polygon::new(3);
                let hexagon = Polygon::new(6);
                let tri_center: C = triangle.perpendicular_bisector();
                let tri_radius: C = triangle.radius();
                let tri_2radius = tri_radius + tri_radius;
                let hex_center: C = hexagon.perpendicular_bisector(); // triangle.height()
                let hex_radius: C = hexagon.radius();
                // (hex_center - tri_center)^2 + slant_height^2 = hex_height^2
                let slant_height = (f1 + f1).sqrt() / (f1 + f1 + f1).sqrt() / fh;
                let lower = f1 / slant_height;
                let middle = fh * slant_height - lower;
                let upper = slant_height - lower;

                vec![
                    [-fh, -lower, -hex_center],
                    [fh, -lower, -hex_center],
                    [-hex_radius, -lower, f0],
                    [hex_radius, -lower, f0],
                    [-fh, -lower, hex_center],
                    [fh, -lower, hex_center],
                    [f0, middle, -tri_2radius],
                    [-hex_radius, middle, tri_radius],
                    [hex_radius, middle, tri_radius],
                    [f0, upper, -tri_radius],
                    [-fh, upper, tri_center],
                    [fh, upper, tri_center],
                ]
            },
        }
    }

    fn edges(&self) -> Vec<Vec<usize>> {
        match self {
            Self::TruncatedTetrahedron => [
                [1, 2, 6], [0, 3, 6], [0, 4, 7],
                [1, 5, 8], [2, 5, 7], [3, 4, 8],
                [0, 1, 9], [2, 4, 10], [3, 5, 11],
                [6, 10, 11], [7, 9, 11], [8, 9, 10],
            ].iter().map(Into::into).collect(),
        }
    }

    fn vertices_per_face(&self) -> Vec<usize> {
        match self {
            Self::TruncatedTetrahedron => vec![3, 6],
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{ArchimedeanSolid, Polyhedral};

    use crate::{Shape, Shaper};
    use crate::prefab::unit_test::{distance_neighbour, equidistant};

    type Real = f64;

    fn make_shape(solid: ArchimedeanSolid) -> Shape<Real, u8> {
        solid.shape(Default::default()).expect("Infallible shape")
    }

    #[test]
    fn truncated_tetrahedron_vertices() {
        let solid = ArchimedeanSolid::TruncatedTetrahedron;
        assert!(solid.vertex_count() == make_shape(solid).vertices().len());
    }

    #[test]
    fn truncated_tetrahedron_centered() {
        equidistant(make_shape(ArchimedeanSolid::TruncatedTetrahedron).vertices());
    }

    #[test]
    fn truncated_tetrahedron_edges() {
        let solid = ArchimedeanSolid::TruncatedTetrahedron;
        let shape = make_shape(solid);
        let vertices = shape.vertices();

        for i in 0..solid.vertex_count() {
            for j in solid.edges()[i].iter().map(Clone::clone).filter(|&x| x > i) {
                distance_neighbour(1., vertices, i, j);
            }
        }
    }
}

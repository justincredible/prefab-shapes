use num_traits::{Float, FloatConst, zero};

use crate::prefab::{
    polygon::Polygon,
    polygonal::Polygonal,
    polyhedral::Polyhedral,
};

/// All possible Platonic solids.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum PlatonicSolid {
    Tetrahedron,
    Hexahedron,
    Octahedron,
    Dodecahedron,
    Icosahedron,
}

impl Polyhedral for PlatonicSolid {
    fn vertices<C>(&self) -> Vec<[C; 3]>
    where C: Float + FloatConst
    {
        match self {
            Self::Tetrahedron => {
                let f0 = zero();
                let f1 = C::one();
                let f2 = f1 + f1;
                let fh = f1 / f2;
                let sr2 = FloatConst::SQRT_2();
                let sr3 = (f2 + f1).sqrt();
                let base = -fh / sr2 / sr3;
                let apex = fh * sr3 / sr2;

                vec![
                    [-fh, base, fh / sr3],
                    [fh, base, fh / sr3],
                    [f0, apex, f0],
                    [f0, base, -f1 / sr3],
                ]
            },
            Self::Hexahedron => {
                let f1 = C::one();
                let f2 = f1 + f1;
                let fh = f1 / f2;

                vec![
                    [-fh, -fh, fh],
                    [fh, -fh, fh],
                    [-fh, fh, fh],
                    [fh, fh, fh],
                    [-fh, -fh, -fh],
                    [fh, -fh, -fh],
                    [-fh, fh, -fh],
                    [fh, fh, -fh],
                ]
            },
            Self::Octahedron => {
                let f0 = zero();
                let half_h = FloatConst::FRAC_1_SQRT_2();

                vec![
                    [f0, half_h, f0],
                    [f0, f0, -half_h],
                    [-half_h, f0, f0],
                    [half_h, f0, f0],
                    [f0, f0, half_h],
                    [f0, -half_h, f0],
                ]
            },
            Self::Dodecahedron => {
                let f0 = zero();
                let f1 = C::one();
                let f2 = f1 + f1;
                let f5 = f2 + f2 + f1;
                let fh = f1 / f2;
                let sr5 = f5.sqrt();
                let phi = fh * (f1 + sr5);
                let pentagon = Polygon::new(5);
                // Alternative radius and middle calculations.
                let pent_radius = fh / pentagon.half_exterior_angle::<C>().sin();
                let pent_center: C = pentagon.perpendicular_bisector();
                let pent_width = pentagon.half_width();
                let pent_middle = pent_radius * pentagon.exterior_angle::<C>().cos();
                let agon_radius = phi * pent_radius;
                // Specific calculation for phi * pent_center to control error.
                let fq = fh * fh;
                let f10 = f5 + f5;
                let f22 = f10 + f10 + f2;
                let agon_center = fq * (f10 + f22 / sr5).sqrt();
                let agon_width = phi * pent_width;
                let agon_middle = fh * pent_radius; // equal to phi * pent_middle for R
                let inner = fh / phi * pent_radius;
                let outer = fh * (phi * pent_radius + pent_radius);

                vec![
                    [f0, pent_radius, outer],
                    [-pent_width, pent_middle, outer],
                    [pent_width, pent_middle, outer],
                    [-fh, -pent_center, outer],
                    [fh, -pent_center, outer],
                    [f0, agon_radius, inner],
                    [-agon_width, agon_middle, inner],
                    [agon_width, agon_middle, inner],
                    [-pent_width, -agon_center, inner],
                    [pent_width, -agon_center, inner],
                    [-pent_width, agon_center, -inner],
                    [pent_width, agon_center, -inner],
                    [-agon_width, -agon_middle, -inner],
                    [agon_width, -agon_middle, -inner],
                    [f0, -agon_radius, -inner],
                    [-fh, pent_center, -outer],
                    [fh, pent_center, -outer],
                    [-pent_width, -pent_middle, -outer],
                    [pent_width, -pent_middle, -outer],
                    [f0, -pent_radius, -outer],
                ]
            },
            Self::Icosahedron => {
                let f0 = zero();
                let f1 = C::one();
                let f2 = f1 + f1;
                let fh = f1 / f2;
                let pentagon = Polygon::new(5);
                let pent_radius = pentagon.radius();
                let pent_center = pentagon.perpendicular_bisector();
                let pent_width: C = pentagon.half_width();
                let pent_middle: C = pentagon.middle();
                let apex = (pent_width / fh - fh) * pent_radius;

                vec![
                    [f0, apex, f0],
                    [f0, fh * pent_radius, -pent_radius],
                    [-pent_width, fh * pent_radius, -pent_middle],
                    [pent_width, fh * pent_radius, -pent_middle],
                    [-fh, fh * pent_radius, pent_center],
                    [fh, fh * pent_radius, pent_center],
                    [-fh, -fh * pent_radius, -pent_center],
                    [fh, -fh * pent_radius, -pent_center],
                    [-pent_width, -fh * pent_radius, pent_middle],
                    [pent_width, -fh * pent_radius, pent_middle],
                    [f0, -fh * pent_radius, pent_radius],
                    [f0, -apex, f0],
                ]
            },
        }
    }

    fn edges(&self) -> Vec<Vec<usize>> {
        match self {
            Self::Tetrahedron => [[1,2,3], [0,2,3], [0,1,3], [0,1,2]].iter().map(Into::into).collect(),
            Self::Hexahedron => [
                [1,2,4], [0,3,5], [0,3,6], [1,2,7],
                [0,5,6], [1,4,7], [2,4,7], [3,5,6],
            ].iter().map(Into::into).collect(),
            Self::Octahedron => [
                [1,2,3,4], [0,2,3,5], [0,1,4,5], [0,1,4,5], [0,2,3,5], [1,2,3,4],
            ].iter().map(Into::into).collect(),
            Self::Dodecahedron => [
                [1,2,5], [0,3,6], [0,4,7], [1,4,8], [2,3,9],
                [0,10,11], [1,10,12], [2,11,13], [3,12,14], [4,13,14],
                [5,6,15], [5,7,16], [6,8,17], [7,9,18], [8,9,19],
                [10,16,17], [11,15,18], [12,15,19], [13,16,19], [14,17,18],
            ].iter().map(Into::into).collect(),
            Self::Icosahedron => [
                [1,2,3,4,5], [0,2,3,6,7], [0,1,4,6,8], [0,1,5,7,9], [0,2,5,8,10], [0,3,5,9,10],
                [1,2,7,8,11], [1,3,6,9,11], [2,4,6,10,11], [3,5,7,10,11], [4,5,8,9,11], [6,7,8,9,10],
            ].iter().map(Into::into).collect(),
        }
    }

    fn vertices_per_face(&self) -> Vec<usize> {
        vec![match self {
            Self::Dodecahedron => 5,
            Self::Hexahedron => 4,
            _ => 3,
        }]
    }

    fn strips(&self) -> Option<Vec<Vec<usize>>> {
        Some(match self {
            Self::Tetrahedron => {
                vec![vec![0, 1, 2, 3, 0, 1]]
            },
            Self::Hexahedron => {
                vec![vec![0, 1, 2, 3, 7, 1, 5, 0, 4, 2, 6, 7, 4, 5]]
            },
            Self::Octahedron => {
                vec![
                     vec![1, 0, 3, 4, 5, 2],
                     vec![4, 0, 2, 1, 5, 3],
                ]
            },
            Self::Dodecahedron => {
                vec![vec![
                     0, 1, 2, 3, 4, 9, 2, 13, 7, 11, 2, 5, 0, 10, 1, 6, 3, 8, 9, 14,
                     13, 18, 11, 16, 5, 15, 10, 17, 6, 12, 8, 17, 14, 19, 18, 17, 16, 15,
                ]]
            },
            Self::Icosahedron => {
                vec![
                     vec![0, 1, 2, 6, 8, 11, 10, 9, 5, 3, 0, 1],
                     vec![0, 2, 4, 8, 10, 11, 9, 7, 3, 1, 0, 2],
                     vec![0, 4, 5, 10, 9, 11, 7, 6, 1, 2, 0, 4],
                ]
            },
        })
    }
}

#[cfg(test)]
mod tests {
    use super::{PlatonicSolid, Polyhedral};

    use crate::{Shape, Shaper};
    use crate::prefab::unit_test::{distance_neighbour, equidistant, near_distance_neighbour};

    type Real = f64;

    #[allow(clippy::approx_constant)]
    const PHI: Real = 1.618_033_988_749_895;
    const DODECA_NEXTS: [[usize; 6]; 20] = [
        [3,4,6,7,10,11], [2,4,5,8,10,12], [1,3,5,9,11,13], [0,2,6,9,12,14], [0,1,7,8,13,14],
        [1,2,6,7,15,16], [0,3,5,8,15,17], [0,4,5,9,16,18], [1,4,6,9,17,19], [2,3,7,8,18,19],
        [0,1,11,12,16,17], [0,2,10,13,15,18], [1,3,10,14,15,19], [2,4,11,14,16,19], [3,4,12,13,17,18],
        [5,6,11,12,18,19], [5,7,10,13,17,19], [6,8,10,14,16,18], [7,9,11,14,15,17], [8,9,12,13,15,16],
    ];


    fn make_shape(solid: PlatonicSolid) -> Shape<Real, u8> {
        solid.shape(Default::default()).expect("Infallible shape")
    }

    #[test]
    fn tetrahedron_vertices() {
        let solid = PlatonicSolid::Tetrahedron;
        assert_eq!(solid.vertex_count(), make_shape(solid).vertices().len());
    }

    #[test]
    fn tetrahedron_faces() {
        let solid = PlatonicSolid::Tetrahedron;
        assert_eq!(solid.faces().len(), 4);
    }

    #[test]
    fn tetrahedron_centered() {
        equidistant(make_shape(PlatonicSolid::Tetrahedron).vertices());
    }

    #[test]
    fn tetrahedron_edges() {
        let solid = PlatonicSolid::Tetrahedron;
        let shape = make_shape(solid);
        let vertices = shape.vertices();

        for i in 0..solid.vertex_count() {
            for j in solid.edges()[i].iter().map(Clone::clone).filter(|&x| x > i) {
                distance_neighbour(1., vertices, i, j);
            }
        }
    }

    #[test]
    fn tetrahedron_diameters() {
        tetrahedron_edges();
    }

    #[test]
    fn hexahedron_vertices() {
        let solid = PlatonicSolid::Hexahedron;
        assert_eq!(solid.vertex_count(), make_shape(solid).vertices().len());
    }

    #[test]
    fn hexahedron_faces() {
        let solid = PlatonicSolid::Hexahedron;
        assert_eq!(solid.faces().len(), 6);
    }

    #[test]
    fn hexahedron_centered() {
        equidistant(make_shape(PlatonicSolid::Hexahedron).vertices());
    }

    #[test]
    fn hexahedron_edges() {
        let solid = PlatonicSolid::Hexahedron;
        let shape = make_shape(solid);
        let vertices = shape.vertices();

        for i in 0..solid.vertex_count() {
            for j in solid.edges()[i].iter().map(Clone::clone).filter(|&x| x > i) {
                distance_neighbour(1., vertices, i, j);
            }
        }
    }

    #[test]
    fn hexahedron_diameters() {
        let solid = PlatonicSolid::Hexahedron;
        let shape = make_shape(solid);
        let vertices = shape.vertices();
        let diameter = Real::sqrt(3.);

        for i in 0..solid.vertex_count() / 2 {
            distance_neighbour(diameter, vertices, i, solid.vertex_count() - 1 - i);
        }
    }

    #[test]
    fn hexahedron_nonadjacents() {
        let solid = PlatonicSolid::Hexahedron;
        let shape = make_shape(solid);
        let vertices = shape.vertices();
        let distance = num_traits::FloatConst::SQRT_2();

        for i in 0..solid.vertex_count() {
            for j in solid.edges()[solid.vertex_count() - 1 - i].iter().map(Clone::clone).filter(|&x| x > i) {
                distance_neighbour(distance, vertices, i, j);
            }
        }
    }

    #[test]
    fn octahedron_vertices() {
        let solid = PlatonicSolid::Octahedron;
        assert_eq!(solid.vertex_count(), make_shape(solid).vertices().len());
    }

    #[test]
    fn octahedron_faces() {
        let solid = PlatonicSolid::Octahedron;
        assert_eq!(solid.faces().len(), 8);
    }

    #[test]
    fn octahedron_centered() {
        equidistant(make_shape(PlatonicSolid::Octahedron).vertices());
    }

    #[test]
    fn octahedron_edges() {
        let solid = PlatonicSolid::Octahedron;
        let shape = make_shape(solid);
        let vertices = shape.vertices();

        for i in 0..solid.vertex_count() {
            for j in solid.edges()[i].iter().map(Clone::clone).filter(|&x| x > i) {
                distance_neighbour(1., vertices, i, j);
            }
        }
    }

    #[test]
    fn octahedron_diameters() {
        let solid = PlatonicSolid::Octahedron;
        let shape = make_shape(solid);
        let vertices = shape.vertices();
        let diameter = num_traits::FloatConst::SQRT_2();

        for i in 0..solid.vertex_count() / 2 {
            distance_neighbour(diameter, vertices, i, solid.vertex_count() - 1 - i);
        }
    }

    #[test]
    fn dodecahedron_vertices() {
        let solid = PlatonicSolid::Dodecahedron;
        assert_eq!(solid.vertex_count(), make_shape(solid).vertices().len());
    }

    #[test]
    fn dodecahedron_faces() {
        let solid = PlatonicSolid::Dodecahedron;
        assert_eq!(solid.faces().len(), 12);
    }

    #[test]
    fn dodecahedron_centered() {
        equidistant(make_shape(PlatonicSolid::Dodecahedron).vertices());
    }

    #[test]
    fn dodecahedron_edges() {
        let solid = PlatonicSolid::Dodecahedron;
        let shape = make_shape(solid);
        let vertices = shape.vertices();

        for i in 0..solid.vertex_count() {
            for j in solid.edges()[i].iter().map(Clone::clone).filter(|&x| x > i) {
                distance_neighbour(1., vertices, i, j);
            }
        }
    }

    #[test]
    fn dodecahedron_diameters() {
        let solid = PlatonicSolid::Dodecahedron;
        let shape = make_shape(solid);
        let vertices = shape.vertices();
        let diameter = Real::sqrt(3. * PHI * PHI);

        for i in 0..solid.vertex_count() / 2 {
            near_distance_neighbour(diameter, 2, vertices, i, solid.vertex_count() - 1 - i);
        }
    }

    #[test]
    fn dodecahedron_nonadjacents_first() {
        let solid = PlatonicSolid::Dodecahedron;
        let shape = make_shape(solid);
        let vertices = shape.vertices();

        for i in 0..solid.vertex_count() {
            for j in DODECA_NEXTS[i].into_iter().filter(|&x| x > i) {
                distance_neighbour(PHI, vertices, i, j);
            }
        }
    }

    #[test]
    fn dodecahedron_nonadjacents_second() {
        let solid = PlatonicSolid::Dodecahedron;
        let shape = make_shape(solid);
        let vertices = shape.vertices();
        let distance = Real::sqrt(2. * PHI * PHI);

        for i in 0..solid.vertex_count() {
            for j in DODECA_NEXTS[solid.vertex_count() - 1 - i].into_iter().filter(|&x| x > i) {
                near_distance_neighbour(distance, 2, vertices, i, j);
            }
        }
    }

    #[test]
    fn dodecahedron_nonadjacents_third() {
        let solid = PlatonicSolid::Dodecahedron;
        let shape = make_shape(solid);
        let vertices = shape.vertices();

        for i in 0..solid.vertex_count() {
            for j in solid.edges()[solid.vertex_count() - 1 - i].iter().map(Clone::clone).filter(|&x| x > i) {
                distance_neighbour(1. + PHI, vertices, i, j);
            }
        }
    }

    #[test]
    fn icosahedron_vertices() {
        let solid = PlatonicSolid::Icosahedron;
        assert_eq!(solid.vertex_count(), make_shape(solid).vertices().len());
    }

    #[test]
    fn icosahedron_faces() {
        let solid = PlatonicSolid::Icosahedron;
        assert_eq!(solid.faces().len(), 20);
    }

    #[test]
    fn icosahedron_centered() {
        equidistant(make_shape(PlatonicSolid::Icosahedron).vertices());
    }

    #[test]
    fn icosahedron_edges() {
        let solid = PlatonicSolid::Icosahedron;
        let shape = make_shape(solid);
        let vertices = shape.vertices();

        for i in 0..solid.vertex_count() {
            for j in solid.edges()[i].iter().map(Clone::clone).filter(|&x| x > i) {
                distance_neighbour(1., vertices, i, j);
            }
        }
    }

    #[test]
    fn icosahedron_diameters() {
        let solid = PlatonicSolid::Icosahedron;
        let shape = make_shape(solid);
        let vertices = shape.vertices();
        let diameter = Real::sqrt(2. + PHI);

        for i in 0..solid.vertex_count() / 2 {
            distance_neighbour(diameter, vertices, i, solid.vertex_count() - 1 - i);
        }
    }

    #[test]
    fn icosahedron_nonadjacents() {
        let solid = PlatonicSolid::Icosahedron;
        let shape = make_shape(solid);
        let vertices = shape.vertices();

        for i in 0..solid.vertex_count() {
            for j in solid.edges()[solid.vertex_count() - 1 - i].iter().map(Clone::clone).filter(|&x| x > i) {
                distance_neighbour(PHI, vertices, i, j);
            }
        }
    }
}

use num_traits::{cast, Float, FloatConst, zero};

use crate::prefab::{
    linear_algebra::{rotation_x, rotation_y, rotation_z},
    polygon::Polygon,
    polygonal::Polygonal,
    polyhedral::Polyhedral,
};

const TRIBONACCI: f64 = 1.839_286_755_214_161_1f64;

/// All possible Archimedean solids.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum ArchimedeanSolid {
    TruncatedTetrahedron,
    Cuboctahedron,
    TruncatedHexahedron,
    TruncatedOctahedron,
    Rhombicuboctahedron,
    TruncatedCuboctahedron,
    SnubCuboctahedronCw,
    SnubCuboctahedronCcw,
    Icosidodecahedron,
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
            Self::Cuboctahedron => {
                let f0 = zero();
                let srh = C::FRAC_1_SQRT_2();

                vec![
                    [f0, srh, srh],
                    [-srh, f0, srh],
                    [srh, f0, srh],
                    [f0, -srh, srh],
                    [-srh, srh, f0],
                    [srh, srh, f0],
                    [-srh, -srh, f0],
                    [srh, -srh, f0],
                    [f0, srh, -srh],
                    [-srh, f0, -srh],
                    [srh, f0, -srh],
                    [f0, -srh, -srh],
                ]
            },
            Self::TruncatedHexahedron => {
                let fh = cast::<_, C>(0.5).unwrap();
                let far = fh + C::FRAC_1_SQRT_2();

                vec![
                    [-fh, far, far],
                    [fh, far, far],
                    [-far, fh, far],
                    [far, fh, far],
                    [-far, -fh, far],
                    [far, -fh, far],
                    [-fh, -far, far],
                    [fh, -far, far],
                    [-far, far, fh],
                    [far, far, fh],
                    [-far, -far, fh],
                    [far, -far, fh],
                    [-far, far, -fh],
                    [far, far, -fh],
                    [-far, -far, -fh],
                    [far, -far, -fh],
                    [-fh, far, -far],
                    [fh, far, -far],
                    [-far, fh, -far],
                    [far, fh, -far],
                    [-far, -fh, -far],
                    [far, -fh, -far],
                    [-fh, -far, -far],
                    [fh, -far, -far],
                ]
            },
            Self::TruncatedOctahedron => {
                let f0 = zero();
                let srh = C::FRAC_1_SQRT_2();
                let sr2 = C::SQRT_2();

                vec![
                    [f0, srh, sr2],
                    [-srh, f0, sr2],
                    [srh, f0, sr2],
                    [f0, -srh, sr2],
                    [f0, sr2, srh],
                    [-sr2, f0, srh],
                    [sr2, f0, srh],
                    [f0, -sr2, srh],
                    [-srh, sr2, f0],
                    [srh, sr2, f0],
                    [-sr2, srh, f0],
                    [sr2, srh, f0],
                    [-sr2, -srh, f0],
                    [sr2, -srh, f0],
                    [-srh, -sr2, f0],
                    [srh, -sr2, f0],
                    [f0, sr2, -srh],
                    [-sr2, f0, -srh],
                    [sr2, f0, -srh],
                    [f0, -sr2, -srh],
                    [f0, srh, -sr2],
                    [-srh, f0, -sr2],
                    [srh, f0, -sr2],
                    [f0, -srh, -sr2],
                ]
            },
            Self::Rhombicuboctahedron => {
                let fh = cast::<_, C>(0.5).unwrap();
                let far = fh + C::FRAC_1_SQRT_2();

                vec![
                    [-fh, fh, far],
                    [fh, fh, far],
                    [-fh, -fh, far],
                    [fh, -fh, far],
                    [-fh, far, fh],
                    [fh, far, fh],
                    [-far, fh, fh],
                    [far, fh, fh],
                    [-far, -fh, fh],
                    [far, -fh, fh],
                    [-fh, -far, fh],
                    [fh, -far, fh],
                    [-fh, far, -fh],
                    [fh, far, -fh],
                    [-far, fh, -fh],
                    [far, fh, -fh],
                    [-far, -fh, -fh],
                    [far, -fh, -fh],
                    [-fh, -far, -fh],
                    [fh, -far, -fh],
                    [-fh, fh, -far],
                    [fh, fh, -far],
                    [-fh, -fh, -far],
                    [fh, -fh, -far],
                ]
            },
            Self::TruncatedCuboctahedron => {
                let fh = cast::<_, C>(0.5).unwrap();
                let near = fh + C::FRAC_1_SQRT_2();
                let far = fh + C::SQRT_2();

                vec![
                    [-fh, near, far],
                    [fh, near, far],
                    [-near, fh, far],
                    [near, fh, far],
                    [-near, -fh, far],
                    [near, -fh, far],
                    [-fh, -near, far],
                    [fh, -near, far],
                    [-fh, far, near],
                    [fh, far, near],
                    [-far, fh, near],
                    [far, fh, near],
                    [-far, -fh, near],
                    [far, -fh, near],
                    [-fh, -far, near],
                    [fh, -far, near],
                    [-near, far, fh],
                    [near, far, fh],
                    [-far, near, fh],
                    [far, near, fh],
                    [-far, -near, fh],
                    [far, -near, fh],
                    [-near, -far, fh],
                    [near, -far, fh],
                    [-near, far, -fh],
                    [near, far, -fh],
                    [-far, near, -fh],
                    [far, near, -fh],
                    [-far, -near, -fh],
                    [far, -near, -fh],
                    [-near, -far, -fh],
                    [near, -far, -fh],
                    [-fh, far, -near],
                    [fh, far, -near],
                    [-far, fh, -near],
                    [far, fh, -near],
                    [-far, -fh, -near],
                    [far, -fh, -near],
                    [-fh, -far, -near],
                    [fh, -far, -near],
                    [-fh, near, -far],
                    [fh, near, -far],
                    [-near, fh, -far],
                    [near, fh, -far],
                    [-near, -fh, -far],
                    [near, -fh, -far],
                    [-fh, -near, -far],
                    [fh, -near, -far],
                ]
            },
            Self::SnubCuboctahedronCw => {
                let f1 = C::one();
                let f2 = f1 + f1;
                let f3 = f2 + f1;
                let f4 = f2 + f2;
                let f6 = f4 + f2;
                let f16 = f4 * f4;
                let f26 = cast::<_, C>(26.).unwrap();
                let fh = cast::<_, C>(0.5).unwrap();
                let sr33 = cast::<_, C>(33.).unwrap().sqrt();
                let t = cast::<_, C>(TRIBONACCI).unwrap();
                let b = (f26 + f6 * sr33).cbrt();
                let a = ((f4 - f16 / b + f2 * b) / f3).sqrt();
                let far = t / a;
                let angle = ((t - f1) / (t + f1)).atan();

                vec![
                    rotation_z([-fh, fh, far], -angle),
                    rotation_z([fh, fh, far], -angle),
                    rotation_z([-fh, -fh, far], -angle),
                    rotation_z([fh, -fh, far], -angle),
                    rotation_y([-fh, far, fh], -angle),
                    rotation_y([fh, far, fh], -angle),
                    rotation_x([-far, fh, fh], angle),
                    rotation_x([far, fh, fh], -angle),
                    rotation_x([-far, -fh, fh], angle),
                    rotation_x([far, -fh, fh], -angle),
                    rotation_y([-fh, -far, fh], angle),
                    rotation_y([fh, -far, fh], angle),
                    rotation_y([-fh, far, -fh], -angle),
                    rotation_y([fh, far, -fh], -angle),
                    rotation_x([-far, fh, -fh], angle),
                    rotation_x([far, fh, -fh], -angle),
                    rotation_x([-far, -fh, -fh], angle),
                    rotation_x([far, -fh, -fh], -angle),
                    rotation_y([-fh, -far, -fh], angle),
                    rotation_y([fh, -far, -fh], angle),
                    rotation_z([-fh, fh, -far], angle),
                    rotation_z([fh, fh, -far], angle),
                    rotation_z([-fh, -fh, -far], angle),
                    rotation_z([fh, -fh, -far], angle),
                ]
            },
            Self::SnubCuboctahedronCcw => {
                let f1 = C::one();
                let f2 = f1 + f1;
                let f3 = f2 + f1;
                let f4 = f2 + f2;
                let f6 = f4 + f2;
                let f16 = f4 * f4;
                let f26 = cast::<_, C>(26.).unwrap();
                let fh = cast::<_, C>(0.5).unwrap();
                let sr33 = cast::<_, C>(33.).unwrap().sqrt();
                let t = cast::<_, C>(TRIBONACCI).unwrap();
                let b = (f26 + f6 * sr33).cbrt();
                let a = ((f4 - f16 / b + f2 * b) / f3).sqrt();
                let far = t / a;
                let angle = ((t - f1) / (t + f1)).atan();

                vec![
                    rotation_z([-fh, fh, far], angle),
                    rotation_z([fh, fh, far], angle),
                    rotation_z([-fh, -fh, far], angle),
                    rotation_z([fh, -fh, far], angle),
                    rotation_y([-fh, far, fh], angle),
                    rotation_y([fh, far, fh], angle),
                    rotation_x([-far, fh, fh], -angle),
                    rotation_x([far, fh, fh], angle),
                    rotation_x([-far, -fh, fh], -angle),
                    rotation_x([far, -fh, fh], angle),
                    rotation_y([-fh, -far, fh], -angle),
                    rotation_y([fh, -far, fh], -angle),
                    rotation_y([-fh, far, -fh], angle),
                    rotation_y([fh, far, -fh], angle),
                    rotation_x([-far, fh, -fh], -angle),
                    rotation_x([far, fh, -fh], angle),
                    rotation_x([-far, -fh, -fh], -angle),
                    rotation_x([far, -fh, -fh], angle),
                    rotation_y([-fh, -far, -fh], -angle),
                    rotation_y([fh, -far, -fh], -angle),
                    rotation_z([-fh, fh, -far], -angle),
                    rotation_z([fh, fh, -far], -angle),
                    rotation_z([-fh, -fh, -far], -angle),
                    rotation_z([fh, -fh, -far], -angle),
                ]
            },
            Self::Icosidodecahedron => {
                let f0 = zero();
                let f1 = C::one();
                let f2 = f1 + f1;
                let f5 = f2 * f2 + f1;
                let fh = f1 / f2;
                let sr5 = f5.sqrt();
                let phi = fh * (f1 + sr5);
                let pentagon = Polygon::new(5);
                let pent_radius: C = pentagon.radius();
                let pent_center: C = pentagon.perpendicular_bisector();
                let pent_middle: C = pentagon.middle();
                let pent_width: C = pentagon.half_width();
                let dec_steep = (C::PI() * f2 / f5).sin();
                let dec_center = dec_steep + (C::PI() / f5).sin();

                vec![
                    [f0, pent_radius, f2 * pent_center],
                    [-pent_width, pent_middle, f2 * pent_center],
                    [pent_width, pent_middle, f2 * pent_center],
                    [-fh, -pent_center, f2 * pent_center],
                    [fh, -pent_center, f2 * pent_center],
                    [-pent_width, phi * pent_center, f2 * (pent_center - pent_middle)],
                    [pent_width, phi * pent_center, f2 * (pent_center - pent_middle)],
                    [-phi * pent_width, -phi * pent_middle, f2 * (pent_center - pent_middle)],
                    [phi * pent_width, -phi * pent_middle, f2 * (pent_center - pent_middle)],
                    [f0, -phi * pent_radius, f2 * (pent_center - pent_middle)],
                    [-fh, dec_center, f0],
                    [fh, dec_center, f0],
                    [-phi * pent_width, dec_steep, f0],
                    [phi * pent_width, dec_steep, f0],
                    [-phi, f0, f0],
                    [phi, f0, f0],
                    [-phi * pent_width, -dec_steep, f0],
                    [phi * pent_width, -dec_steep, f0],
                    [-fh, -dec_center, f0],
                    [fh, -dec_center, f0],
                    [f0, phi * pent_radius, -f2 * (pent_center - pent_middle)],
                    [-phi * pent_width, phi * pent_middle, -f2 * (pent_center - pent_middle)],
                    [phi * pent_width, phi * pent_middle, -f2 * (pent_center - pent_middle)],
                    [-pent_width, -phi * pent_center, -f2 * (pent_center - pent_middle)],
                    [pent_width, -phi * pent_center, -f2 * (pent_center - pent_middle)],
                    [-fh, pent_center, -f2 * pent_center],
                    [fh, pent_center, -f2 * pent_center],
                    [-pent_width, -pent_middle, -f2 * pent_center],
                    [pent_width, -pent_middle, -f2 * pent_center],
                    [f0, -pent_radius, -f2 * pent_center],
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
            Self::Cuboctahedron => [
                [1, 2, 4, 5], [0, 3, 4, 6], [0, 3, 5, 7], [1, 2, 6, 7],
                [0, 1, 8, 9], [0, 2, 8, 10], [1, 3, 9, 11], [2, 3, 10, 11],
                [4, 5, 9, 10], [4, 6, 8, 11], [5, 7, 8, 11], [6, 7, 9, 10],
            ].iter().map(Into::into).collect(),
            Self::TruncatedHexahedron => [
                [1, 2, 8], [0, 3, 9], [0, 4, 8], [1, 5, 9],
                [2, 6, 10], [3, 7, 11], [4, 7, 10], [5, 6, 11],
                [0, 2, 12], [1, 3, 13], [4, 6, 14], [5, 7, 15],
                [8, 16, 18], [9, 17, 19], [10, 20, 22], [11, 21, 23],
                [12, 17, 18], [13, 16, 19], [12, 16, 20], [13, 17, 21],
                [14, 18, 22], [15, 19, 23], [14, 20, 23], [15, 21, 22],
            ].iter().map(Into::into).collect(),
            Self::TruncatedOctahedron => [
                [1, 2, 4], [0, 3, 5], [0, 3, 6], [1, 2, 7],
                [0, 8, 9], [1, 10, 12], [2, 11, 13], [3, 14, 15],
                [4, 10, 16], [4, 11, 16], [5, 8, 17], [6, 9, 18],
                [5, 14, 17], [6, 15, 18], [7, 12, 19], [7, 13, 19],
                [8, 9, 20], [10, 12, 21], [11, 13, 22], [14, 15, 23],
                [16, 21, 22], [17, 20, 23], [18, 20, 23], [19, 21, 22],
            ].iter().map(Into::into).collect(),
            Self::Rhombicuboctahedron => [
                [1, 2, 4, 6], [0, 3, 5, 7], [0, 3, 8, 10], [1, 2, 9, 11],
                [0, 5, 6, 12], [1, 4, 7, 13], [0, 4, 8, 14], [1, 5, 9, 15],
                [2, 6, 10, 16], [3, 7, 11, 17], [2, 8, 11, 18], [3, 9, 10, 19],
                [4, 13, 14, 20], [5, 12, 15, 21], [6, 12, 16, 20], [7, 13, 17, 21],
                [8, 14, 18, 22], [9, 15, 19, 23], [10, 16, 19, 22], [11, 17, 18, 23],
                [12, 14, 21, 22], [13, 15, 20, 23], [16, 18, 20, 23], [17, 19, 21, 22],
            ].iter().map(Into::into).collect(),
            Self::TruncatedCuboctahedron => [
                [1, 2, 8], [0, 3, 9], [0, 4, 10], [1, 5, 11],
                [2, 6, 12], [3, 7, 13], [4, 7, 14], [5, 6, 15],
                [0, 9, 16], [1, 8, 17], [2, 12, 18], [3, 13, 19],
                [4, 10, 20], [5, 11, 21], [6, 15, 22], [7, 14, 23],
                [8, 18, 24], [9, 19, 25], [10, 16, 26], [11, 17, 27],
                [12, 22, 28], [13, 23, 29], [14, 20, 30], [15, 21, 31],
                [16, 26, 32], [17, 27, 33], [18, 24, 34], [19, 25, 35],
                [20, 30, 36], [21, 31, 37], [22, 28, 38], [23, 29, 39],
                [24, 33, 40], [25, 32, 41], [26, 36, 42], [27, 37, 43],
                [28, 34, 44], [29, 35, 45], [30, 39, 46], [31, 38, 47],
                [32, 41, 42], [33, 40, 43], [34, 40, 44], [35, 41, 45],
                [36, 42, 46], [37, 43, 47], [38, 44, 47], [39, 45, 46],
            ].iter().map(Into::into).collect(),
            Self::SnubCuboctahedronCw => [
                [1, 2, 4, 5, 6], [0, 3, 5, 7, 9], [0, 3, 6, 8, 10], [1, 2, 9, 10, 11],
                [0, 5, 6, 12, 14], [0, 1, 4, 7, 13], [0, 2, 4, 8, 14], [1, 5, 9, 13, 15],
                [2, 6, 10, 16, 18], [1, 3, 7, 11, 17], [2, 3, 8, 11, 18], [3, 9, 10, 17, 19],
                [4, 13, 14, 20, 21], [5, 7, 12, 15, 21], [4, 6, 12, 16, 20], [7, 13, 17, 21, 23],
                [8, 14, 18, 20, 22], [9, 11, 15, 19, 23], [8, 10, 16, 19, 22], [11, 17, 18, 22, 23],
                [12, 14, 16, 21, 22], [12, 13, 15, 20, 23], [16, 18, 19, 20, 23], [15, 17, 19, 21, 22],
            ].iter().map(Into::into).collect(),
            Self::SnubCuboctahedronCcw => [
                [1, 2, 4, 6, 8], [0, 3, 4, 5, 7], [0, 3, 8, 10, 11], [1, 2, 7, 9, 11],
                [0, 1, 5, 6, 12], [1, 4, 7, 13, 15], [0, 4, 8, 12, 14], [1, 3, 5, 9, 15],
                [0, 2, 6, 10, 16], [3, 7, 11, 17, 19], [2, 8, 11, 16, 18], [2, 3, 9, 10, 19],
                [4, 6, 13, 14, 20], [5, 12, 15, 20, 21], [6, 12, 16, 20, 22], [5, 7, 13, 17, 21],
                [8, 10, 14, 18, 22], [9, 15, 19, 21, 23], [10, 16, 19, 22, 23], [9, 11, 17, 18, 23],
                [12, 13, 14, 21, 22], [13, 15, 17, 20, 23], [14, 16, 18, 20, 23], [17, 18, 19, 21, 22],
            ].iter().map(Into::into).collect(),
            Self::Icosidodecahedron => [
                [1, 2, 5, 6], [0, 3, 5, 7], [0, 4, 6, 8], [1, 4, 7, 9], [2, 3, 8, 9],
                [0, 1, 10, 12], [0, 2, 11, 13], [1, 3, 14, 16], [2, 4, 15, 17], [3, 4, 18, 19],
                [5, 11, 12, 20], [6, 10, 13, 20], [5, 10, 14, 21], [6, 11, 15, 22], [7, 12, 16, 21],
                [8, 13, 17, 22], [7, 14, 18, 23], [8, 15, 19, 24], [9, 16, 19, 23], [9, 17, 18, 24],
                [10, 11, 25, 26], [12, 14, 25, 27], [13, 15, 26, 28], [16, 18, 27, 29], [17, 19, 28, 29],
                [20, 21, 26, 27], [20, 22, 25, 28], [21, 23, 25, 29], [22, 24, 26, 29], [23, 24, 27, 28],
            ].iter().map(Into::into).collect(),
        }
    }

    fn vertices_per_face(&self) -> Vec<usize> {
        match self {
            Self::TruncatedTetrahedron => vec![3, 6],
            Self::Cuboctahedron => vec![3, 4],
            Self::TruncatedHexahedron => vec![3, 8],
            Self::TruncatedOctahedron => vec![4, 6],
            Self::Rhombicuboctahedron => vec![3, 4],
            Self::TruncatedCuboctahedron => vec![4, 6, 8],
            Self::SnubCuboctahedronCw => vec![3, 4],
            Self::SnubCuboctahedronCcw => vec![3, 4],
            Self::Icosidodecahedron => vec![3, 5],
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

    #[test]
    fn cuboctahedron_vertices() {
        let solid = ArchimedeanSolid::Cuboctahedron;
        assert!(solid.vertex_count() == make_shape(solid).vertices().len());
    }

    #[test]
    fn cuboctahedron_centered() {
        equidistant(make_shape(ArchimedeanSolid::Cuboctahedron).vertices());
    }

    #[test]
    fn cuboctahedron_edges() {
        let solid = ArchimedeanSolid::Cuboctahedron;
        let shape = make_shape(solid);
        let vertices = shape.vertices();

        for i in 0..solid.vertex_count() {
            for j in solid.edges()[i].iter().map(Clone::clone).filter(|&x| x > i) {
                distance_neighbour(1., vertices, i, j);
            }
        }
    }

    #[test]
    fn truncated_hexahedron_vertices() {
        let solid = ArchimedeanSolid::TruncatedHexahedron;
        assert!(solid.vertex_count() == make_shape(solid).vertices().len());
    }

    #[test]
    fn truncated_hexahedron_centered() {
        equidistant(make_shape(ArchimedeanSolid::TruncatedHexahedron).vertices());
    }

    #[test]
    fn truncated_hexahedron_edges() {
        let solid = ArchimedeanSolid::TruncatedHexahedron;
        let shape = make_shape(solid);
        let vertices = shape.vertices();

        for i in 0..solid.vertex_count() {
            for j in solid.edges()[i].iter().map(Clone::clone).filter(|&x| x > i) {
                distance_neighbour(1., vertices, i, j);
            }
        }
    }

    #[test]
    fn truncated_octahedron_vertices() {
        let solid = ArchimedeanSolid::TruncatedOctahedron;
        assert!(solid.vertex_count() == make_shape(solid).vertices().len());
    }

    #[test]
    fn truncated_octahedron_centered() {
        equidistant(make_shape(ArchimedeanSolid::TruncatedOctahedron).vertices());
    }

    #[test]
    fn truncated_octahedron_edges() {
        let solid = ArchimedeanSolid::TruncatedOctahedron;
        let shape = make_shape(solid);
        let vertices = shape.vertices();

        for i in 0..solid.vertex_count() {
            for j in solid.edges()[i].iter().map(Clone::clone).filter(|&x| x > i) {
                distance_neighbour(1., vertices, i, j);
            }
        }
    }

    #[test]
    fn rhombicuboctahedron_vertices() {
        let solid = ArchimedeanSolid::Rhombicuboctahedron;
        assert!(solid.vertex_count() == make_shape(solid).vertices().len());
    }

    #[test]
    fn rhombicuboctahedron_centered() {
        equidistant(make_shape(ArchimedeanSolid::Rhombicuboctahedron).vertices());
    }

    #[test]
    fn rhombicuboctahedron_edges() {
        let solid = ArchimedeanSolid::Rhombicuboctahedron;
        let shape = make_shape(solid);
        let vertices = shape.vertices();

        for i in 0..solid.vertex_count() {
            for j in solid.edges()[i].iter().map(Clone::clone).filter(|&x| x > i) {
                distance_neighbour(1., vertices, i, j);
            }
        }
    }

    #[test]
    fn truncated_cuboctahedron_vertices() {
        let solid = ArchimedeanSolid::TruncatedCuboctahedron;
        assert!(solid.vertex_count() == make_shape(solid).vertices().len());
    }

    #[test]
    fn truncated_cuboctahedron_centered() {
        equidistant(make_shape(ArchimedeanSolid::TruncatedCuboctahedron).vertices());
    }

    #[test]
    fn truncated_cuboctahedron_edges() {
        let solid = ArchimedeanSolid::TruncatedCuboctahedron;
        let shape = make_shape(solid);
        let vertices = shape.vertices();

        for i in 0..solid.vertex_count() {
            for j in solid.edges()[i].iter().map(Clone::clone).filter(|&x| x > i) {
                distance_neighbour(1., vertices, i, j);
            }
        }
    }

    #[test]
    fn snub_cuboctahedron_cw_vertices() {
        let solid = ArchimedeanSolid::SnubCuboctahedronCw;
        assert!(solid.vertex_count() == make_shape(solid).vertices().len());
    }

    #[test]
    fn snub_cuboctahedron_cw_centered() {
        equidistant(make_shape(ArchimedeanSolid::SnubCuboctahedronCw).vertices());
    }

    #[test]
    fn snub_cuboctahedron_cw_edges() {
        let solid = ArchimedeanSolid::SnubCuboctahedronCw;
        let shape = make_shape(solid);
        let vertices = shape.vertices();

        for i in 0..solid.vertex_count() {
            for j in solid.edges()[i].iter().map(Clone::clone).filter(|&x| x > i) {
                distance_neighbour(1., vertices, i, j);
            }
        }
    }

    #[test]
    fn snub_cuboctahedron_ccw_vertices() {
        let solid = ArchimedeanSolid::SnubCuboctahedronCcw;
        assert!(solid.vertex_count() == make_shape(solid).vertices().len());
    }

    #[test]
    fn snub_cuboctahedron_ccw_centered() {
        equidistant(make_shape(ArchimedeanSolid::SnubCuboctahedronCcw).vertices());
    }

    #[test]
    fn snub_cuboctahedron_ccw_edges() {
        let solid = ArchimedeanSolid::SnubCuboctahedronCcw;
        let shape = make_shape(solid);
        let vertices = shape.vertices();

        for i in 0..solid.vertex_count() {
            for j in solid.edges()[i].iter().map(Clone::clone).filter(|&x| x > i) {
                distance_neighbour(1., vertices, i, j);
            }
        }
    }

    #[test]
    fn icosidodecahedron_vertices() {
        let solid = ArchimedeanSolid::Icosidodecahedron;
        assert!(solid.vertex_count() == make_shape(solid).vertices().len());
    }

    #[test]
    fn icosidodecahedron_centered() {
        equidistant(make_shape(ArchimedeanSolid::Icosidodecahedron).vertices());
    }

    #[test]
    fn icosidodecahedron_edges() {
        let solid = ArchimedeanSolid::Icosidodecahedron;
        let shape = make_shape(solid);
        let vertices = shape.vertices();

        for i in 0..solid.vertex_count() {
            for j in solid.edges()[i].iter().map(Clone::clone).filter(|&x| x > i) {
                distance_neighbour(1., vertices, i, j);
            }
        }
    }
}

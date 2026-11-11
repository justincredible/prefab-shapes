use num_traits::{cast, Float, FloatConst, zero};

use crate::prefab::{
    linear_algebra::{rotation_axis, rotation_x, rotation_y, rotation_z},
    polygon::Polygon,
    polygonal::Polygonal,
    polyhedral::Polyhedral,
};

const TRIBONACCI: f64 = 1.839_286_755_214_161_1f64;
const XI: f64 = 0.943_151_259_243_881_8_f64;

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
    TruncatedDodecahedron,
    TruncatedIcosahedron,
    Rhombicosidodecahedron,
    TruncatedIcosidodecahedron,
    SnubIcosidodecahedronCw,
    SnubIcosidodecahedronCcw,
}

impl Polyhedral for ArchimedeanSolid {
    fn vertices<C>(&self) -> Vec<[C; 3]>
    where C: Float + FloatConst
    {
        match self {
            Self::TruncatedTetrahedron => {
                let f0 = zero();
                let f1 = C::one();
                let f2 = f1 + f1;
                let fh = f1 / f2;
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
                let f1 = C::one();
                let f2 = f1 + f1;
                let fh = f1 / f2;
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
                let f1 = C::one();
                let f2 = f1 + f1;
                let fh = f1 / f2;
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
                let f1 = C::one();
                let f2 = f1 + f1;
                let fh = f1 / f2;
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
                let f26 = f16 + f16 - f6;
                let fh = f1 / f2;
                let sr33 = (f16 + f16 + f1).sqrt();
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
                let f26 = f16 + f16 - f6;
                let fh = f1 / f2;
                let sr33 = (f16 + f16 + f1).sqrt();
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
                let f5 = f2 + f2 + f1;
                let fh = f1 / f2;
                let sr5 = f5.sqrt();
                let phi = fh * (f1 + sr5);
                let pentagon = Polygon::new(5);
                let pent_radius: C = pentagon.radius();
                let pent_center: C = pentagon.perpendicular_bisector();
                let pent_middle: C = pentagon.middle();
                let pent_width: C = pentagon.half_width();
                let dec_center: C = pentagon.height();
                let steep = pentagon.exterior_angle::<C>().sin();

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
                    [-phi * pent_width, steep, f0],
                    [phi * pent_width, steep, f0],
                    [-phi, f0, f0],
                    [phi, f0, f0],
                    [-phi * pent_width, -steep, f0],
                    [phi * pent_width, -steep, f0],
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
            Self::TruncatedDodecahedron => {
                let f0 = zero();
                let f1 = C::one();
                let f2 = f1 + f1;
                let f5 = f2 + f2 + f1;
                let fh = f1 / f2;
                let f3q = fh + fh * fh;
                let sr5 = f5.sqrt();
                let dphi = f1 + sr5;
                let phi = fh * dphi;
                let phi2 = phi + f1;
                let hphi3 = f1 + fh * sr5;
                let pentagon = Polygon::new(5);
                let pent_radius: C = pentagon.radius();
                let pent_center: C = pentagon.perpendicular_bisector();
                let pent_middle: C = pentagon.middle();
                let dec_radius: C = pentagon.width();
                // Although the derivation is correct, this orientation is particularly unstable.
                // Even precise values calculated at a higher precision only satisfy the edge lengths.
                // This artificial error ensures the first vertex has the midpoint calculated radius.
                let dec_center = pentagon.height::<C>() + fh * C::epsilon();
                let steep = pentagon.exterior_angle::<C>().sin();
                let decagon = IsogonalDecagon::new(f1, phi2);
                // Both equivalent expressions have errors such that the exact value is between them.
                let decagon_middle_height = fh * (decagon.upper_height() + phi * steep - decagon.lower_height());
                // This artifical error fixes some edges.
                let decagon_upper_height = decagon.upper_height() + fh * C::epsilon();
                let ring = fh * decagon.anti_distance(f1);
                let tri_inner = ring + (f3q - (decagon.top_height() - dphi * pent_radius).powi(2)).sqrt();
                let tri_outer = tri_inner + (f1 - ((dphi - phi2) * pent_radius).powi(2)).sqrt();
                let dec_outer = tri_outer + (f3q - (phi2 * pent_radius - pentagon.height()).powi(2)).sqrt();

                vec![
                    [-fh, dec_center, dec_outer],
                    [fh, dec_center, dec_outer],
                    [-fh * phi2, steep, dec_outer],
                    [fh * phi2, steep, dec_outer],
                    [-dec_radius, f0, dec_outer],
                    [dec_radius, f0, dec_outer],
                    [-fh * phi2, -steep, dec_outer],
                    [fh * phi2, -steep, dec_outer],
                    [-fh, -dec_center, dec_outer],
                    [fh, -dec_center, dec_outer],
                    [f0, phi2 * pent_radius, tri_outer],
                    [-hphi3, phi2 * pent_middle, tri_outer],
                    [hphi3, phi2 * pent_middle, tri_outer],
                    [-fh * phi2, -phi2 * pent_center, tri_outer],
                    [fh * phi2, -phi2 * pent_center, tri_outer],
                    [f0, dphi * pent_radius, tri_inner],
                    [-phi2, dphi * pent_middle, tri_inner],
                    [phi2, dphi * pent_middle, tri_inner],
                    [-phi, -dphi * pent_center, tri_inner],
                    [phi, -dphi * pent_center, tri_inner],
                    [-decagon.top_width(), decagon.top_height(), ring],
                    [decagon.top_width(), decagon.top_height(), ring],
                    [-decagon.upper_width(), decagon_upper_height, ring],
                    [decagon.upper_width(), decagon_upper_height, ring],
                    [-decagon.middle_width(), decagon_middle_height, ring],
                    [decagon.middle_width(), decagon_middle_height, ring],
                    [-decagon.lower_width(), -decagon.lower_height(), ring],
                    [decagon.lower_width(), -decagon.lower_height(), ring],
                    [-decagon.bottom_width(), -decagon.bottom_height(), ring],
                    [decagon.bottom_width(), -decagon.bottom_height(), ring],
                    [-decagon.bottom_width(), decagon.bottom_height(), -ring],
                    [decagon.bottom_width(), decagon.bottom_height(), -ring],
                    [-decagon.lower_width(), decagon.lower_height(), -ring],
                    [decagon.lower_width(), decagon.lower_height(), -ring],
                    [-decagon.middle_width(), -decagon_middle_height, -ring],
                    [decagon.middle_width(), -decagon_middle_height, -ring],
                    [-decagon.upper_width(), -decagon_upper_height, -ring],
                    [decagon.upper_width(), -decagon_upper_height, -ring],
                    [-decagon.top_width(), -decagon.top_height(), -ring],
                    [decagon.top_width(), -decagon.top_height(), -ring],
                    [-phi, dphi * pent_center, -tri_inner],
                    [phi, dphi * pent_center, -tri_inner],
                    [-phi2, -dphi * pent_middle, -tri_inner],
                    [phi2, -dphi * pent_middle, -tri_inner],
                    [f0, -dphi * pent_radius, -tri_inner],
                    [-fh * phi2, phi2 * pent_center, -tri_outer],
                    [fh * phi2, phi2 * pent_center, -tri_outer],
                    [-hphi3, -phi2 * pent_middle, -tri_outer],
                    [hphi3, -phi2 * pent_middle, -tri_outer],
                    [f0, -phi2 * pent_radius, -tri_outer],
                    [-fh, dec_center, -dec_outer],
                    [fh, dec_center, -dec_outer],
                    [-fh * phi2, steep, -dec_outer],
                    [fh * phi2, steep, -dec_outer],
                    [-dec_radius, f0, -dec_outer],
                    [dec_radius, f0, -dec_outer],
                    [-fh * phi2, -steep, -dec_outer],
                    [fh * phi2, -steep, -dec_outer],
                    [-fh, -dec_center, -dec_outer],
                    [fh, -dec_center, -dec_outer],
                ]
            },
            Self::TruncatedIcosahedron => {
                let f0 = zero();
                let f1 = C::one();
                let f2 = f1 + f1;
                let f5 = f2 + f2 + f1;
                let fh = f1 / f2;
                let f3q = fh + fh * fh;
                let sr5 = f5.sqrt();
                let phi = fh * (f1 + sr5);
                let pentagon = Polygon::new(5);
                let pent_radius: C = pentagon.radius();
                let pent_center: C = pentagon.perpendicular_bisector();
                let pent_middle: C = pentagon.middle();
                let pent_width: C = pentagon.half_width();
                let outer_dec = IsogonalDecagon::new(phi, f1);
                let inner_dec = IsogonalDecagon::new(f1, f2);
                // The artificial error added here fixes the vertex radii.
                let inner_bottom_height = inner_dec.bottom_height() + C::epsilon();
                let ring = fh * inner_dec.anti_distance(f1);
                let hex_inner = ring + inner_dec.middle_distance(outer_dec);
                let hex_outer = hex_inner + (f3q - (outer_dec.bottom_height() - f2 * pent_center).powi(2)).sqrt();
                let pent_outer = hex_outer + (f1 - pent_radius.powi(2)).sqrt();

                vec![
                    [f0, pent_radius, pent_outer],
                    [-pent_width, pent_middle, pent_outer],
                    [pent_width, pent_middle, pent_outer],
                    [-fh, -pent_center, pent_outer],
                    [fh, -pent_center, pent_outer],
                    [f0, f2 * pent_radius, hex_outer],
                    [-phi, f2 * pent_middle, hex_outer],
                    [phi, f2 * pent_middle, hex_outer],
                    [-f1, -f2 * pent_center, hex_outer],
                    [f1, -f2 * pent_center, hex_outer],
                    [-outer_dec.top_width(), outer_dec.top_height(), hex_inner],
                    [outer_dec.top_width(), outer_dec.top_height(), hex_inner],
                    [-outer_dec.upper_width(), outer_dec.upper_height(), hex_inner],
                    [outer_dec.upper_width(), outer_dec.upper_height(), hex_inner],
                    [-outer_dec.middle_width(), outer_dec.middle_height(), hex_inner],
                    [outer_dec.middle_width(), outer_dec.middle_height(), hex_inner],
                    [-outer_dec.lower_width(), -outer_dec.lower_height(), hex_inner],
                    [outer_dec.lower_width(), -outer_dec.lower_height(), hex_inner],
                    [-outer_dec.bottom_width(), -outer_dec.bottom_height(), hex_inner],
                    [outer_dec.bottom_width(), -outer_dec.bottom_height(), hex_inner],
                    [-inner_dec.top_width(), inner_dec.top_height(), ring],
                    [inner_dec.top_width(), inner_dec.top_height(), ring],
                    [-inner_dec.upper_width(), inner_dec.upper_height(), ring],
                    [inner_dec.upper_width(), inner_dec.upper_height(), ring],
                    [-inner_dec.middle_width(), inner_dec.middle_height(), ring],
                    [inner_dec.middle_width(), inner_dec.middle_height(), ring],
                    [-inner_dec.lower_width(), -inner_dec.lower_height(), ring],
                    [inner_dec.lower_width(), -inner_dec.lower_height(), ring],
                    [-inner_dec.bottom_width(), -inner_bottom_height, ring],
                    [inner_dec.bottom_width(), -inner_bottom_height, ring],
                    [-inner_dec.bottom_width(), inner_bottom_height, -ring],
                    [inner_dec.bottom_width(), inner_bottom_height, -ring],
                    [-inner_dec.lower_width(), inner_dec.lower_height(), -ring],
                    [inner_dec.lower_width(), inner_dec.lower_height(), -ring],
                    [-inner_dec.middle_width(), -inner_dec.middle_height(), -ring],
                    [inner_dec.middle_width(), -inner_dec.middle_height(), -ring],
                    [-inner_dec.upper_width(), -inner_dec.upper_height(), -ring],
                    [inner_dec.upper_width(), -inner_dec.upper_height(), -ring],
                    [-inner_dec.top_width(), -inner_dec.top_height(), -ring],
                    [inner_dec.top_width(), -inner_dec.top_height(), -ring],
                    [-outer_dec.bottom_width(), outer_dec.bottom_height(), -hex_inner],
                    [outer_dec.bottom_width(), outer_dec.bottom_height(), -hex_inner],
                    [-outer_dec.lower_width(), outer_dec.lower_height(), -hex_inner],
                    [outer_dec.lower_width(), outer_dec.lower_height(), -hex_inner],
                    [-outer_dec.middle_width(), -outer_dec.middle_height(), -hex_inner],
                    [outer_dec.middle_width(), -outer_dec.middle_height(), -hex_inner],
                    [-outer_dec.upper_width(), -outer_dec.upper_height(), -hex_inner],
                    [outer_dec.upper_width(), -outer_dec.upper_height(), -hex_inner],
                    [-outer_dec.top_width(), -outer_dec.top_height(), -hex_inner],
                    [outer_dec.top_width(), -outer_dec.top_height(), -hex_inner],
                    [-f1, f2 * pent_center, -hex_outer],
                    [f1, f2 * pent_center, -hex_outer],
                    [-phi, -f2 * pent_middle, -hex_outer],
                    [phi, -f2 * pent_middle, -hex_outer],
                    [f0, -f2 * pent_radius, -hex_outer],
                    [-fh, pent_center, -pent_outer],
                    [fh, pent_center, -pent_outer],
                    [-pent_width, -pent_middle, -pent_outer],
                    [pent_width, -pent_middle, -pent_outer],
                    [f0, -pent_radius, -pent_outer],
                ]
            },
            Self::Rhombicosidodecahedron => {
                let f0 = zero();
                let f1 = C::one();
                let f2 = f1 + f1;
                let f5 = f2 + f2 + f1;
                let fh = f1 / f2;
                let sr5 = f5.sqrt();
                let phi = fh * (f1 + sr5);
                let phi2 = phi + f1;
                let hphi3 = phi + fh;
                let pentagon = Polygon::new(5);
                let pent_radius: C = pentagon.radius();
                let pent_middle: C = pentagon.middle();
                let pent_center: C = pentagon.perpendicular_bisector();
                let pent_width: C = pentagon.half_width();
                let dec_center: C = pentagon.height();
                let hphi2 = fh + pent_width;
                let steep = pentagon.exterior_angle::<C>().sin();
                let decagon = IsogonalDecagon::new(f1, phi);
                let ring = fh * (f2 - hphi2.powi(2) - (phi2 * (pent_radius - pent_center)).powi(2)).sqrt();
                let pent_dec_height_diff = phi2 * pent_radius - decagon.bottom_height();
                let dec_inner = ring + (f1 - fh * hphi2 - pent_dec_height_diff.powi(2)).sqrt();
                let dec_outer = dec_inner + (f1 - (decagon.top_height() - dec_center).powi(2)).sqrt();
                // The artificial error added here fixes the vertex radii.
                let error = (f1 + C::epsilon()) * C::epsilon();
                let pent_outer = dec_outer + (f1 - (dec_center - pent_center).powi(2)).sqrt() + error;

                vec![
                    [f0, pent_radius, pent_outer],
                    [-pent_width, pent_middle, pent_outer],
                    [pent_width, pent_middle, pent_outer],
                    [-fh, -pent_center, pent_outer],
                    [fh, -pent_center, pent_outer],
                    [-fh, dec_center, dec_outer],
                    [fh, dec_center, dec_outer],
                    [-hphi2, steep, dec_outer],
                    [hphi2, steep, dec_outer],
                    [-phi, f0, dec_outer],
                    [phi, f0, dec_outer],
                    [-hphi2, -steep, dec_outer],
                    [hphi2, -steep, dec_outer],
                    [-fh, -dec_center, dec_outer],
                    [fh, -dec_center, dec_outer],
                    [-decagon.top_width(), decagon.top_height(), dec_inner],
                    [decagon.top_width(), decagon.top_height(), dec_inner],
                    [-decagon.upper_width(), decagon.upper_height(), dec_inner],
                    [decagon.upper_width(), decagon.upper_height(), dec_inner],
                    [-decagon.middle_width(), decagon.middle_height(), dec_inner],
                    [decagon.middle_width(), decagon.middle_height(), dec_inner],
                    [-decagon.lower_width(), -decagon.lower_height(), dec_inner],
                    [decagon.lower_width(), -decagon.lower_height(), dec_inner],
                    [-decagon.bottom_width(), -decagon.bottom_height(), dec_inner],
                    [decagon.bottom_width(), -decagon.bottom_height(), dec_inner],
                    [-hphi2, phi2 * pent_center, ring],
                    [hphi2, phi2 * pent_center, ring],
                    [-hphi3, -phi2 * pent_middle, ring],
                    [hphi3, -phi2 * pent_middle, ring],
                    [f0, -phi2 * pent_radius, ring],
                    [f0, phi2 * pent_radius, -ring],
                    [-hphi3, phi2 * pent_middle, -ring],
                    [hphi3, phi2 * pent_middle, -ring],
                    [-hphi2, -phi2 * pent_center, -ring],
                    [hphi2, -phi2 * pent_center, -ring],
                    [-decagon.bottom_width(), decagon.bottom_height(), -dec_inner],
                    [decagon.bottom_width(), decagon.bottom_height(), -dec_inner],
                    [-decagon.lower_width(), decagon.lower_height(), -dec_inner],
                    [decagon.lower_width(), decagon.lower_height(), -dec_inner],
                    [-decagon.middle_width(), -decagon.middle_height(), -dec_inner],
                    [decagon.middle_width(), -decagon.middle_height(), -dec_inner],
                    [-decagon.upper_width(), -decagon.upper_height(), -dec_inner],
                    [decagon.upper_width(), -decagon.upper_height(), -dec_inner],
                    [-decagon.top_width(), -decagon.top_height(), -dec_inner],
                    [decagon.top_width(), -decagon.top_height(), -dec_inner],
                    [-fh, dec_center, -dec_outer],
                    [fh, dec_center, -dec_outer],
                    [-hphi2, steep, -dec_outer],
                    [hphi2, steep, -dec_outer],
                    [-phi, f0, -dec_outer],
                    [phi, f0, -dec_outer],
                    [-hphi2, -steep, -dec_outer],
                    [hphi2, -steep, -dec_outer],
                    [-fh, -dec_center, -dec_outer],
                    [fh, -dec_center, -dec_outer],
                    [-fh, pent_center, -pent_outer],
                    [fh, pent_center, -pent_outer],
                    [-pent_width, -pent_middle, -pent_outer],
                    [pent_width, -pent_middle, -pent_outer],
                    [f0, -pent_radius, -pent_outer],
                ]
            },
            Self::TruncatedIcosidodecahedron => {
                let f0 = zero();
                let f1 = C::one();
                let f2 = f1 + f1;
                let f5 = f2 + f2 + f1;
                let fh = f1 / f2;
                let sr5 = f5.sqrt();
                let phi = fh * (f1 + sr5);
                let dphi = phi + phi;
                let phi2 = phi + f1;
                let hphi2 = fh * phi2;
                let pentagon = Polygon::new(5);
                let dec_center: C = pentagon.height();
                let steep = pentagon.exterior_angle::<C>().sin();
                let outer_dec = IsogonalDecagon::new(f1, f2);
                let inout_dec = IsogonalDecagon::new(phi2, f1);
                let mid_dec = IsogonalDecagon::new(dphi, f1);
                let outin_dec = IsogonalDecagon::new(phi2, f2);
                let inner_dec = IsogonalDecagon::new(f1, phi + f2);
                // With this orientation even exact values fail uniform radii, but this fixes the edges.
                let inner_lower_height = inner_dec.lower_height() - (f1 + C::epsilon()) * C::epsilon();
                let irreg_inner = fh * inner_dec.anti_distance(f2);
                let next_inner = irreg_inner + inner_dec.top_distance(outin_dec);
                let irreg_middle = next_inner + outin_dec.top_distance(mid_dec);
                let next_outer = irreg_middle + mid_dec.top_distance(inout_dec);
                let irreg_outer = next_outer + inout_dec.top_distance(outer_dec);
                let dec_outer = irreg_outer + (f1 - (outer_dec.top_height() - dec_center).powi(2)).sqrt();

                vec![
                    [-fh, dec_center, dec_outer],
                    [fh, dec_center, dec_outer],
                    [-hphi2, steep, dec_outer],
                    [hphi2, steep, dec_outer],
                    [-phi, f0, dec_outer],
                    [phi, f0, dec_outer],
                    [-hphi2, -steep, dec_outer],
                    [hphi2, -steep, dec_outer],
                    [-fh, -dec_center, dec_outer],
                    [fh, -dec_center, dec_outer],
                    [-outer_dec.top_width(), outer_dec.top_height(), irreg_outer],
                    [outer_dec.top_width(), outer_dec.top_height(), irreg_outer],
                    [-outer_dec.upper_width(), outer_dec.upper_height(), irreg_outer],
                    [outer_dec.upper_width(), outer_dec.upper_height(), irreg_outer],
                    [-outer_dec.middle_width(), outer_dec.middle_height(), irreg_outer],
                    [outer_dec.middle_width(), outer_dec.middle_height(), irreg_outer],
                    [-outer_dec.lower_width(), -outer_dec.lower_height(), irreg_outer],
                    [outer_dec.lower_width(), -outer_dec.lower_height(), irreg_outer],
                    [-outer_dec.bottom_width(), -outer_dec.bottom_height(), irreg_outer],
                    [outer_dec.bottom_width(), -outer_dec.bottom_height(), irreg_outer],
                    [-inout_dec.top_width(), inout_dec.top_height(), next_outer],
                    [inout_dec.top_width(), inout_dec.top_height(), next_outer],
                    [-inout_dec.upper_width(), inout_dec.upper_height(), next_outer],
                    [inout_dec.upper_width(), inout_dec.upper_height(), next_outer],
                    [-inout_dec.middle_width(), inout_dec.middle_height(), next_outer],
                    [inout_dec.middle_width(), inout_dec.middle_height(), next_outer],
                    [-inout_dec.lower_width(), -inout_dec.lower_height(), next_outer],
                    [inout_dec.lower_width(), -inout_dec.lower_height(), next_outer],
                    [-inout_dec.bottom_width(), -inout_dec.bottom_height(), next_outer],
                    [inout_dec.bottom_width(), -inout_dec.bottom_height(), next_outer],
                    [-mid_dec.top_width(), mid_dec.top_height(), irreg_middle],
                    [mid_dec.top_width(), mid_dec.top_height(), irreg_middle],
                    [-mid_dec.upper_width(), mid_dec.upper_height(), irreg_middle],
                    [mid_dec.upper_width(), mid_dec.upper_height(), irreg_middle],
                    [-mid_dec.middle_width(), mid_dec.middle_height(), irreg_middle],
                    [mid_dec.middle_width(), mid_dec.middle_height(), irreg_middle],
                    [-mid_dec.lower_width(), -mid_dec.lower_height(), irreg_middle],
                    [mid_dec.lower_width(), -mid_dec.lower_height(), irreg_middle],
                    [-mid_dec.bottom_width(), -mid_dec.bottom_height(), irreg_middle],
                    [mid_dec.bottom_width(), -mid_dec.bottom_height(), irreg_middle],
                    [-outin_dec.top_width(), outin_dec.top_height(), next_inner],
                    [outin_dec.top_width(), outin_dec.top_height(), next_inner],
                    [-outin_dec.upper_width(), outin_dec.upper_height(), next_inner],
                    [outin_dec.upper_width(), outin_dec.upper_height(), next_inner],
                    [-outin_dec.middle_width(), outin_dec.middle_height(), next_inner],
                    [outin_dec.middle_width(), outin_dec.middle_height(), next_inner],
                    [-outin_dec.lower_width(), -outin_dec.lower_height(), next_inner],
                    [outin_dec.lower_width(), -outin_dec.lower_height(), next_inner],
                    [-outin_dec.bottom_width(), -outin_dec.bottom_height(), next_inner],
                    [outin_dec.bottom_width(), -outin_dec.bottom_height(), next_inner],
                    [-inner_dec.top_width(), inner_dec.top_height(), irreg_inner],
                    [inner_dec.top_width(), inner_dec.top_height(), irreg_inner],
                    [-inner_dec.upper_width(), inner_dec.upper_height(), irreg_inner],
                    [inner_dec.upper_width(), inner_dec.upper_height(), irreg_inner],
                    [-inner_dec.middle_width(), inner_dec.middle_height(), irreg_inner],
                    [inner_dec.middle_width(), inner_dec.middle_height(), irreg_inner],
                    [-inner_dec.lower_width(), -inner_lower_height, irreg_inner],
                    [inner_dec.lower_width(), -inner_lower_height, irreg_inner],
                    [-inner_dec.bottom_width(), -inner_dec.bottom_height(), irreg_inner],
                    [inner_dec.bottom_width(), -inner_dec.bottom_height(), irreg_inner],
                    [-inner_dec.bottom_width(), inner_dec.bottom_height(), -irreg_inner],
                    [inner_dec.bottom_width(), inner_dec.bottom_height(), -irreg_inner],
                    [-inner_dec.lower_width(), inner_lower_height, -irreg_inner],
                    [inner_dec.lower_width(), inner_lower_height, -irreg_inner],
                    [-inner_dec.middle_width(), -inner_dec.middle_height(), -irreg_inner],
                    [inner_dec.middle_width(), -inner_dec.middle_height(), -irreg_inner],
                    [-inner_dec.upper_width(), -inner_dec.upper_height(), -irreg_inner],
                    [inner_dec.upper_width(), -inner_dec.upper_height(), -irreg_inner],
                    [-inner_dec.top_width(), -inner_dec.top_height(), -irreg_inner],
                    [inner_dec.top_width(), -inner_dec.top_height(), -irreg_inner],
                    [-outin_dec.bottom_width(), outin_dec.bottom_height(), -next_inner],
                    [outin_dec.bottom_width(), outin_dec.bottom_height(), -next_inner],
                    [-outin_dec.lower_width(), outin_dec.lower_height(), -next_inner],
                    [outin_dec.lower_width(), outin_dec.lower_height(), -next_inner],
                    [-outin_dec.middle_width(), -outin_dec.middle_height(), -next_inner],
                    [outin_dec.middle_width(), -outin_dec.middle_height(), -next_inner],
                    [-outin_dec.upper_width(), -outin_dec.upper_height(), -next_inner],
                    [outin_dec.upper_width(), -outin_dec.upper_height(), -next_inner],
                    [-outin_dec.top_width(), -outin_dec.top_height(), -next_inner],
                    [outin_dec.top_width(), -outin_dec.top_height(), -next_inner],
                    [-mid_dec.bottom_width(), mid_dec.bottom_height(), -irreg_middle],
                    [mid_dec.bottom_width(), mid_dec.bottom_height(), -irreg_middle],
                    [-mid_dec.lower_width(), mid_dec.lower_height(), -irreg_middle],
                    [mid_dec.lower_width(), mid_dec.lower_height(), -irreg_middle],
                    [-mid_dec.middle_width(), -mid_dec.middle_height(), -irreg_middle],
                    [mid_dec.middle_width(), -mid_dec.middle_height(), -irreg_middle],
                    [-mid_dec.upper_width(), -mid_dec.upper_height(), -irreg_middle],
                    [mid_dec.upper_width(), -mid_dec.upper_height(), -irreg_middle],
                    [-mid_dec.top_width(), -mid_dec.top_height(), -irreg_middle],
                    [mid_dec.top_width(), -mid_dec.top_height(), -irreg_middle],
                    [-inout_dec.bottom_width(), inout_dec.bottom_height(), -next_outer],
                    [inout_dec.bottom_width(), inout_dec.bottom_height(), -next_outer],
                    [-inout_dec.lower_width(), inout_dec.lower_height(), -next_outer],
                    [inout_dec.lower_width(), inout_dec.lower_height(), -next_outer],
                    [-inout_dec.middle_width(), -inout_dec.middle_height(), -next_outer],
                    [inout_dec.middle_width(), -inout_dec.middle_height(), -next_outer],
                    [-inout_dec.upper_width(), -inout_dec.upper_height(), -next_outer],
                    [inout_dec.upper_width(), -inout_dec.upper_height(), -next_outer],
                    [-inout_dec.top_width(), -inout_dec.top_height(), -next_outer],
                    [inout_dec.top_width(), -inout_dec.top_height(), -next_outer],
                    [-outer_dec.bottom_width(), outer_dec.bottom_height(), -irreg_outer],
                    [outer_dec.bottom_width(), outer_dec.bottom_height(), -irreg_outer],
                    [-outer_dec.lower_width(), outer_dec.lower_height(), -irreg_outer],
                    [outer_dec.lower_width(), outer_dec.lower_height(), -irreg_outer],
                    [-outer_dec.middle_width(), -outer_dec.middle_height(), -irreg_outer],
                    [outer_dec.middle_width(), -outer_dec.middle_height(), -irreg_outer],
                    [-outer_dec.upper_width(), -outer_dec.upper_height(), -irreg_outer],
                    [outer_dec.upper_width(), -outer_dec.upper_height(), -irreg_outer],
                    [-outer_dec.top_width(), -outer_dec.top_height(), -irreg_outer],
                    [outer_dec.top_width(), -outer_dec.top_height(), -irreg_outer],
                    [-fh, dec_center, -dec_outer],
                    [fh, dec_center, -dec_outer],
                    [-hphi2, steep, -dec_outer],
                    [hphi2, steep, -dec_outer],
                    [-phi, f0, -dec_outer],
                    [phi, f0, -dec_outer],
                    [-hphi2, -steep, -dec_outer],
                    [hphi2, -steep, -dec_outer],
                    [-fh, -dec_center, -dec_outer],
                    [fh, -dec_center, -dec_outer],
                ]
            },
            Self::SnubIcosidodecahedronCw => {
                let f0 = zero();
                let f1 = C::one();
                let f2 = f1 + f1;
                let f5 = f2 + f2 + f1;
                let fh = f1 / f2;
                let sr5 = f5.sqrt();
                let phi = fh * (f1 + sr5);
                let phi2 = phi + f1;
                let hphi3 = phi + fh;
                let pentagon = Polygon::new(5);
                let pent_radius: C = pentagon.radius();
                let pent_middle: C = pentagon.middle();
                let pent_center: C = pentagon.perpendicular_bisector();
                let pent_width: C = pentagon.half_width();
                let dec_center: C = pentagon.height();
                let hphi2 = fh + pent_width;
                let steep = pentagon.exterior_angle::<C>().sin();
                let decagon = IsogonalDecagon::new(f1, phi);
                let ring = fh * (f2 - hphi2.powi(2) - (phi2 * (pent_radius - pent_center)).powi(2)).sqrt();
                let pent_dec_height_diff = phi2 * pent_radius - decagon.bottom_height();
                let dec_inner = ring + (f1 - fh * hphi2 - pent_dec_height_diff.powi(2)).sqrt();
                let dec_outer = dec_inner + (f1 - (decagon.top_height() - dec_center).powi(2)).sqrt();
                let pent_outer = dec_outer + (f1 - (dec_center - pent_center).powi(2)).sqrt();
                // These adjustments help some edges and do not trouble the others.
                let ring = ring - fh * C::epsilon();
                let hphi2 = hphi2 - fh * C::epsilon();
                let steep = steep + fh * C::epsilon();
                let dec_inner = dec_inner + fh * C::epsilon();
                let z_axis = [f0, f0, f1];
                let mid_down = [f0, -f2 / sr5, f1 / sr5];
                let right_mid = rotation_z(mid_down, pentagon.exterior_angle());
                let right_up = rotation_z(right_mid, pentagon.exterior_angle());
                let left_up = [-right_up[0], right_up[1], right_up[2]];
                let left_mid = [-right_mid[0], right_mid[1], right_mid[2]];
                let xi = cast::<_, C>(XI).unwrap();
                let xi_len = f2 * xi * (f1 - xi).sqrt();
                let p_len2 = xi.powi(2) + phi.powi(4)*(f1 - xi).powi(2) + phi2*(f2 * xi.powi(2) + xi - phi2).powi(2);
                // The artificial error corrects the numerical error of this expression.
                let far = (p_len2 / xi_len.powi(2) - pent_radius.powi(2)).sqrt() + (f5 + f1) * C::epsilon();
                // The artificial error offsets the numerical error of the following expression.
                let error = (f5 + f5 - fh + fh.powi(3)) * C::epsilon();
                // q = (1,1,ϕ³); a = (0,1,ϕ); angle = arccos((p - proj(a,p)·(q - proj(a,q)) / |p| / |q|));
                let angle = (phi2 * (xi + f2) * (f1 - xi).sqrt() / (xi + xi)).acos() + error;
                let distance = pent_outer - far;
                let neg_neg = twist_and_shift(-angle, -distance);
                let pos_pos = twist_and_shift(angle, distance);

                vec![
                    neg_neg(z_axis, [f0, pent_radius, pent_outer]),
                    neg_neg(z_axis, [-pent_width, pent_middle, pent_outer]),
                    neg_neg(z_axis, [pent_width, pent_middle, pent_outer]),
                    neg_neg(z_axis, [-fh, -pent_center, pent_outer]),
                    neg_neg(z_axis, [fh, -pent_center, pent_outer]),
                    neg_neg(left_up, [-fh, dec_center, dec_outer]),
                    neg_neg(right_up, [fh, dec_center, dec_outer]),
                    neg_neg(left_up, [-hphi2, steep, dec_outer]),
                    neg_neg(right_up, [hphi2, steep, dec_outer]),
                    neg_neg(left_mid, [-phi, f0, dec_outer]),
                    neg_neg(right_mid, [phi, f0, dec_outer]),
                    neg_neg(left_mid, [-hphi2, -steep, dec_outer]),
                    neg_neg(right_mid, [hphi2, -steep, dec_outer]),
                    neg_neg(mid_down, [-fh, -dec_center, dec_outer]),
                    neg_neg(mid_down, [fh, -dec_center, dec_outer]),
                    neg_neg(left_up, [-decagon.top_width(), decagon.top_height(), dec_inner]),
                    neg_neg(right_up, [decagon.top_width(), decagon.top_height(), dec_inner]),
                    neg_neg(left_up, [-decagon.upper_width(), decagon.upper_height(), dec_inner]),
                    neg_neg(right_up, [decagon.upper_width(), decagon.upper_height(), dec_inner]),
                    neg_neg(left_mid, [-decagon.middle_width(), decagon.middle_height(), dec_inner]),
                    neg_neg(right_mid, [decagon.middle_width(), decagon.middle_height(), dec_inner]),
                    neg_neg(left_mid, [-decagon.lower_width(), -decagon.lower_height(), dec_inner]),
                    neg_neg(right_mid, [decagon.lower_width(), -decagon.lower_height(), dec_inner]),
                    neg_neg(mid_down, [-decagon.bottom_width(), -decagon.bottom_height(), dec_inner]),
                    neg_neg(mid_down, [decagon.bottom_width(), -decagon.bottom_height(), dec_inner]),
                    neg_neg(left_up, [-hphi2, phi2 * pent_center, ring]),
                    neg_neg(right_up, [hphi2, phi2 * pent_center, ring]),
                    neg_neg(left_mid, [-hphi3, -phi2 * pent_middle, ring]),
                    neg_neg(right_mid, [hphi3, -phi2 * pent_middle, ring]),
                    neg_neg(mid_down, [f0, -phi2 * pent_radius, ring]),
                    pos_pos(mid_down, [f0, phi2 * pent_radius, -ring]),
                    pos_pos(right_mid, [-hphi3, phi2 * pent_middle, -ring]),
                    pos_pos(left_mid, [hphi3, phi2 * pent_middle, -ring]),
                    pos_pos(right_up, [-hphi2, -phi2 * pent_center, -ring]),
                    pos_pos(left_up, [hphi2, -phi2 * pent_center, -ring]),
                    pos_pos(mid_down, [-decagon.bottom_width(), decagon.bottom_height(), -dec_inner]),
                    pos_pos(mid_down, [decagon.bottom_width(), decagon.bottom_height(), -dec_inner]),
                    pos_pos(right_mid, [-decagon.lower_width(), decagon.lower_height(), -dec_inner]),
                    pos_pos(left_mid, [decagon.lower_width(), decagon.lower_height(), -dec_inner]),
                    pos_pos(right_mid, [-decagon.middle_width(), -decagon.middle_height(), -dec_inner]),
                    pos_pos(left_mid, [decagon.middle_width(), -decagon.middle_height(), -dec_inner]),
                    pos_pos(right_up, [-decagon.upper_width(), -decagon.upper_height(), -dec_inner]),
                    pos_pos(left_up, [decagon.upper_width(), -decagon.upper_height(), -dec_inner]),
                    pos_pos(right_up, [-decagon.top_width(), -decagon.top_height(), -dec_inner]),
                    pos_pos(left_up, [decagon.top_width(), -decagon.top_height(), -dec_inner]),
                    pos_pos(mid_down, [-fh, dec_center, -dec_outer]),
                    pos_pos(mid_down, [fh, dec_center, -dec_outer]),
                    pos_pos(right_mid, [-hphi2, steep, -dec_outer]),
                    pos_pos(left_mid, [hphi2, steep, -dec_outer]),
                    pos_pos(right_mid, [-phi, f0, -dec_outer]),
                    pos_pos(left_mid, [phi, f0, -dec_outer]),
                    pos_pos(right_up, [-hphi2, -steep, -dec_outer]),
                    pos_pos(left_up, [hphi2, -steep, -dec_outer]),
                    pos_pos(right_up, [-fh, -dec_center, -dec_outer]),
                    pos_pos(left_up, [fh, -dec_center, -dec_outer]),
                    pos_pos(z_axis, [-fh, pent_center, -pent_outer]),
                    pos_pos(z_axis, [fh, pent_center, -pent_outer]),
                    pos_pos(z_axis, [-pent_width, -pent_middle, -pent_outer]),
                    pos_pos(z_axis, [pent_width, -pent_middle, -pent_outer]),
                    pos_pos(z_axis, [f0, -pent_radius, -pent_outer]),
                ]
            },
            Self::SnubIcosidodecahedronCcw => {
                let f0 = zero();
                let f1 = C::one();
                let f2 = f1 + f1;
                let f5 = f2 + f2 + f1;
                let fh = f1 / f2;
                let sr5 = f5.sqrt();
                let phi = fh * (f1 + sr5);
                let phi2 = phi + f1;
                let hphi3 = phi + fh;
                let pentagon = Polygon::new(5);
                let pent_radius: C = pentagon.radius();
                let pent_middle: C = pentagon.middle();
                let pent_center: C = pentagon.perpendicular_bisector();
                let pent_width: C = pentagon.half_width();
                let dec_center: C = pentagon.height();
                let hphi2 = fh + pent_width;
                let steep = pentagon.exterior_angle::<C>().sin();
                let decagon = IsogonalDecagon::new(f1, phi);
                let ring = fh * (f2 - hphi2.powi(2) - (phi2 * (pent_radius - pent_center)).powi(2)).sqrt();
                let pent_dec_height_diff = phi2 * pent_radius - decagon.bottom_height();
                let dec_inner = ring + (f1 - fh * hphi2 - pent_dec_height_diff.powi(2)).sqrt();
                let dec_outer = dec_inner + (f1 - (decagon.top_height() - dec_center).powi(2)).sqrt();
                let pent_outer = dec_outer + (f1 - (dec_center - pent_center).powi(2)).sqrt();
                // These adjustments help some edges and do not trouble the others.
                let ring = ring - fh * C::epsilon();
                let hphi2 = hphi2 - fh * C::epsilon();
                let steep = steep + fh * C::epsilon();
                let dec_inner = dec_inner + fh * C::epsilon();
                let z_axis = [f0, f0, f1];
                let mid_down = [f0, -f2 / sr5, f1 / sr5];
                let right_mid = rotation_z(mid_down, pentagon.exterior_angle());
                let right_up = rotation_z(right_mid, pentagon.exterior_angle());
                let left_up = [-right_up[0], right_up[1], right_up[2]];
                let left_mid = [-right_mid[0], right_mid[1], right_mid[2]];
                let xi = cast::<_, C>(XI).unwrap();
                let xi_len = f2 * xi * (f1 - xi).sqrt();
                let p_len2 = xi.powi(2) + phi.powi(4)*(f1 - xi).powi(2) + phi2*(f2 * xi.powi(2) + xi - phi2).powi(2);
                // The artificial error corrects the numerical error of this expression.
                let far = (p_len2 / xi_len.powi(2) - pent_radius.powi(2)).sqrt() + (f5 + f1) * C::epsilon();
                // The artificial error offsets the numerical error of the following expression.
                let error = (f5 + f5 - fh + fh.powi(3)) * C::epsilon();
                // q = (1,1,ϕ³); a = (0,1,ϕ); angle = arccos((p - proj(a,p)·(q - proj(a,q)) / |p| / |q|));
                let angle = (phi2 * (xi + f2) * (f1 - xi).sqrt() / (xi + xi)).acos() + error;
                let distance = pent_outer - far;
                let pos_neg = twist_and_shift(angle, -distance);
                let neg_pos = twist_and_shift(-angle, distance);

                vec![
                    pos_neg(z_axis, [f0, pent_radius, pent_outer]),
                    pos_neg(z_axis, [-pent_width, pent_middle, pent_outer]),
                    pos_neg(z_axis, [pent_width, pent_middle, pent_outer]),
                    pos_neg(z_axis, [-fh, -pent_center, pent_outer]),
                    pos_neg(z_axis, [fh, -pent_center, pent_outer]),
                    pos_neg(left_up, [-fh, dec_center, dec_outer]),
                    pos_neg(right_up, [fh, dec_center, dec_outer]),
                    pos_neg(left_up, [-hphi2, steep, dec_outer]),
                    pos_neg(right_up, [hphi2, steep, dec_outer]),
                    pos_neg(left_mid, [-phi, f0, dec_outer]),
                    pos_neg(right_mid, [phi, f0, dec_outer]),
                    pos_neg(left_mid, [-hphi2, -steep, dec_outer]),
                    pos_neg(right_mid, [hphi2, -steep, dec_outer]),
                    pos_neg(mid_down, [-fh, -dec_center, dec_outer]),
                    pos_neg(mid_down, [fh, -dec_center, dec_outer]),
                    pos_neg(left_up, [-decagon.top_width(), decagon.top_height(), dec_inner]),
                    pos_neg(right_up, [decagon.top_width(), decagon.top_height(), dec_inner]),
                    pos_neg(left_up, [-decagon.upper_width(), decagon.upper_height(), dec_inner]),
                    pos_neg(right_up, [decagon.upper_width(), decagon.upper_height(), dec_inner]),
                    pos_neg(left_mid, [-decagon.middle_width(), decagon.middle_height(), dec_inner]),
                    pos_neg(right_mid, [decagon.middle_width(), decagon.middle_height(), dec_inner]),
                    pos_neg(left_mid, [-decagon.lower_width(), -decagon.lower_height(), dec_inner]),
                    pos_neg(right_mid, [decagon.lower_width(), -decagon.lower_height(), dec_inner]),
                    pos_neg(mid_down, [-decagon.bottom_width(), -decagon.bottom_height(), dec_inner]),
                    pos_neg(mid_down, [decagon.bottom_width(), -decagon.bottom_height(), dec_inner]),
                    pos_neg(left_up, [-hphi2, phi2 * pent_center, ring]),
                    pos_neg(right_up, [hphi2, phi2 * pent_center, ring]),
                    pos_neg(left_mid, [-hphi3, -phi2 * pent_middle, ring]),
                    pos_neg(right_mid, [hphi3, -phi2 * pent_middle, ring]),
                    pos_neg(mid_down, [f0, -phi2 * pent_radius, ring]),
                    neg_pos(mid_down, [f0, phi2 * pent_radius, -ring]),
                    neg_pos(right_mid, [-hphi3, phi2 * pent_middle, -ring]),
                    neg_pos(left_mid, [hphi3, phi2 * pent_middle, -ring]),
                    neg_pos(right_up, [-hphi2, -phi2 * pent_center, -ring]),
                    neg_pos(left_up, [hphi2, -phi2 * pent_center, -ring]),
                    neg_pos(mid_down, [-decagon.bottom_width(), decagon.bottom_height(), -dec_inner]),
                    neg_pos(mid_down, [decagon.bottom_width(), decagon.bottom_height(), -dec_inner]),
                    neg_pos(right_mid, [-decagon.lower_width(), decagon.lower_height(), -dec_inner]),
                    neg_pos(left_mid, [decagon.lower_width(), decagon.lower_height(), -dec_inner]),
                    neg_pos(right_mid, [-decagon.middle_width(), -decagon.middle_height(), -dec_inner]),
                    neg_pos(left_mid, [decagon.middle_width(), -decagon.middle_height(), -dec_inner]),
                    neg_pos(right_up, [-decagon.upper_width(), -decagon.upper_height(), -dec_inner]),
                    neg_pos(left_up, [decagon.upper_width(), -decagon.upper_height(), -dec_inner]),
                    neg_pos(right_up, [-decagon.top_width(), -decagon.top_height(), -dec_inner]),
                    neg_pos(left_up, [decagon.top_width(), -decagon.top_height(), -dec_inner]),
                    neg_pos(mid_down, [-fh, dec_center, -dec_outer]),
                    neg_pos(mid_down, [fh, dec_center, -dec_outer]),
                    neg_pos(right_mid, [-hphi2, steep, -dec_outer]),
                    neg_pos(left_mid, [hphi2, steep, -dec_outer]),
                    neg_pos(right_mid, [-phi, f0, -dec_outer]),
                    neg_pos(left_mid, [phi, f0, -dec_outer]),
                    neg_pos(right_up, [-hphi2, -steep, -dec_outer]),
                    neg_pos(left_up, [hphi2, -steep, -dec_outer]),
                    neg_pos(right_up, [-fh, -dec_center, -dec_outer]),
                    neg_pos(left_up, [fh, -dec_center, -dec_outer]),
                    neg_pos(z_axis, [-fh, pent_center, -pent_outer]),
                    neg_pos(z_axis, [fh, pent_center, -pent_outer]),
                    neg_pos(z_axis, [-pent_width, -pent_middle, -pent_outer]),
                    neg_pos(z_axis, [pent_width, -pent_middle, -pent_outer]),
                    neg_pos(z_axis, [f0, -pent_radius, -pent_outer]),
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
            Self::TruncatedDodecahedron => [
                [1, 2, 10], [0, 3, 10], [0, 4, 11], [1, 5, 12], [2, 6, 11],
                [3, 7, 12], [4, 8, 13], [5, 9, 14], [6, 9, 13], [7, 8, 14],
                [0, 1, 15], [2, 4, 16], [3, 5, 17], [6, 8, 18], [7, 9, 19],
                [10, 20, 21], [11, 22, 24], [12, 23, 25], [13, 26, 28], [14, 27, 29],
                [15, 21, 30], [15, 20, 31], [16, 24, 32], [17, 25, 33], [16, 22, 34],
                [17, 23, 35], [18, 28, 36], [19, 29, 37], [18, 26, 38], [19, 27, 39],
                [20, 32, 40], [21, 33, 41], [22, 30, 40], [23, 31, 41], [24, 36, 42],
                [25, 37, 43], [26, 34, 42], [27, 35, 43], [28, 39, 44], [29, 38, 44],
                [30, 32, 45], [31, 33, 46], [34, 36, 47], [35, 37, 48], [38, 39, 49],
                [40, 50, 52], [41, 51, 53], [42, 54, 56], [43, 55, 57], [44, 58, 59],
                [45, 51, 52], [46, 50, 53], [45, 50, 54], [46, 51, 55], [47, 52, 56],
                [48, 53, 57], [47, 54, 58], [48, 55, 59], [49, 56, 59], [49, 57, 58],
            ].iter().map(Into::into).collect(),
            Self::TruncatedIcosahedron => [
                [1, 2, 5], [0, 3, 6], [0, 4, 7], [1, 4, 8], [2, 3, 9],
                [0, 10, 11], [1, 12, 14], [2, 13, 15], [3, 16, 18], [4, 17, 19],
                [5, 12, 20], [5, 13, 21], [6, 10, 22], [7, 11, 23], [6, 16, 24],
                [7, 17, 25], [8, 14, 26], [9, 15, 27], [8, 19, 28], [9, 18, 29],
                [10, 21, 30], [11, 20, 31], [12, 24, 32], [13, 25, 33], [14, 22, 34],
                [15, 23, 35], [16, 28, 36], [17, 29, 37], [18, 26, 38], [19, 27, 39],
                [20, 32, 40], [21, 33, 41], [22, 30, 42], [23, 31, 43], [24, 36, 44],
                [25, 37, 45], [26, 34, 46], [27, 35, 47], [28, 39, 48], [29, 38, 49],
                [30, 41, 50], [31, 40, 51], [32, 44, 50], [33, 45, 51], [34, 42, 52],
                [35, 43, 53], [36, 48, 52], [37, 49, 53], [38, 46, 54], [39, 47, 54],
                [40, 42, 55], [41, 43, 56], [44, 46, 57], [45, 47, 58], [48, 49, 59],
                [50, 56, 57], [51, 55, 58], [52, 55, 59], [53, 56, 59], [54, 57, 58],
            ].iter().map(Into::into).collect(),
            Self::Rhombicosidodecahedron => [
                [1, 2, 5, 6], [0, 3, 7, 9], [0, 4, 8, 10], [1, 4, 11, 13], [2, 3, 12, 14],
                [0, 6, 7, 15], [0, 5, 8, 16], [1, 5, 9, 17], [2, 6, 10, 18], [1, 7, 11, 19],
                [2, 8, 12, 20], [3, 9, 13, 21], [4, 10, 14, 22], [3, 11, 14, 23], [4, 12, 13, 24],
                [5, 16, 25, 30], [6, 15, 26, 30], [7, 19, 25, 31], [8, 20, 26, 32], [9, 17, 27, 31],
                [10, 18, 28, 32], [11, 23, 27, 33], [12, 24, 28, 34], [13, 21, 29, 33], [14, 22, 29, 34],
                [15, 17, 35, 37], [16, 18, 36, 38], [19, 21, 39, 41], [20, 22, 40, 42], [23, 24, 43, 44],
                [15, 16, 35, 36], [17, 19, 37, 39], [18, 20, 38, 40], [21, 23, 41, 43], [22, 24, 42, 44],
                [25, 30, 37, 45], [26, 30, 38, 46], [25, 31, 35, 47], [26, 32, 36, 48], [27, 31, 41, 49],
                [28, 32, 42, 50], [27, 33, 39, 51], [28, 34, 40, 52], [29, 33, 44, 53], [29, 34, 43, 54],
                [35, 46, 47, 55], [36, 45, 48, 56], [37, 45, 49, 55], [38, 46, 50, 56], [39, 47, 51, 57],
                [40, 48, 52, 58], [41, 49, 53, 57], [42, 50, 54, 58], [43, 51, 54, 59], [44, 52, 53, 59],
                [45, 47, 56, 57], [46, 48, 55, 58], [49, 51, 55, 59], [50, 52, 56, 59], [53, 54, 57, 58],
            ].iter().map(Into::into).collect(),
            Self::TruncatedIcosidodecahedron => [
                [1, 2, 10], [0, 3, 11], [0, 4, 12], [1, 5, 13], [2, 6, 14],
                [3, 7, 15], [4, 8, 16], [5, 9, 17], [6, 9, 18], [7, 8, 19],
                [0, 11, 20], [1, 10, 21], [2, 14, 22], [3, 15, 23], [4, 12, 24],
                [5, 13, 25], [6, 18, 26], [7, 19, 27], [8, 16, 28], [9, 17, 29],
                [10, 22, 30], [11, 23, 31], [12, 20, 32], [13, 21, 33], [14, 26, 34],
                [15, 27, 35], [16, 24, 36], [17, 25, 37], [18, 29, 38], [19, 28, 39],
                [20, 32, 40], [21, 33, 41], [22, 30, 42], [23, 31, 43], [24, 36, 44],
                [25, 37, 45], [26, 34, 46], [27, 35, 47], [28, 39, 48], [29, 38, 49],
                [30, 50, 60], [31, 51, 61], [32, 52, 62], [33, 53, 63], [34, 54, 64],
                [35, 55, 65], [36, 56, 66], [37, 57, 67], [38, 58, 68], [39, 59, 69],
                [40, 51, 70], [41, 50, 71], [42, 54, 72], [43, 55, 73], [44, 52, 74],
                [45, 53, 75], [46, 58, 76], [47, 59, 77], [48, 56, 78], [49, 57, 79],
                [40, 62, 70], [41, 63, 71], [42, 60, 72], [43, 61, 73], [44, 66, 74],
                [45, 67, 75], [46, 64, 76], [47, 65, 77], [48, 69, 78], [49, 68, 79],
                [50, 60, 80], [51, 61, 81], [52, 62, 82], [53, 63, 83], [54, 64, 84],
                [55, 65, 85], [56, 66, 86], [57, 67, 87], [58, 68, 88], [59, 69, 89],
                [70, 81, 90], [71, 80, 91], [72, 84, 92], [73, 85, 93], [74, 82, 94],
                [75, 83, 95], [76, 88, 96], [77, 89, 97], [78, 86, 98], [79, 87, 99],
                [80, 91, 100], [81, 90, 101], [82, 94, 102], [83, 95, 103], [84, 92, 104],
                [85, 93, 105], [86, 98, 106], [87, 99, 107], [88, 96, 108], [89, 97, 109],
                [90, 102, 110], [91, 103, 111], [92, 100, 112], [93, 101, 113], [94, 106, 114],
                [95, 107, 115], [96, 104, 116], [97, 105, 117], [98, 109, 118], [99, 108, 119],
                [100, 111, 112], [101, 110, 113], [102, 110, 114], [103, 111, 115], [104, 112, 116],
                [105, 113, 117], [106, 114, 118], [107, 115, 119], [108, 116, 119], [109, 117, 118],
            ].iter().map(Into::into).collect(),
            Self::SnubIcosidodecahedronCw => [
                [1, 2, 5, 6, 8], [0, 3, 5, 7, 9], [0, 4, 8, 10, 12], [1, 4, 9, 11, 13],
                [2, 3, 12, 13, 14], [0, 1, 6, 7, 15], [0, 5, 8, 15, 16], [1, 5, 9, 17, 19],
                [0, 2, 6, 10, 18], [1, 3, 7, 11, 19], [2, 8, 12, 18, 20], [3, 9, 13, 21, 23],
                [2, 4, 10, 14, 22], [3, 4, 11, 14, 23], [4, 12, 13, 22, 24], [5, 6, 16, 25, 30],
                [6, 15, 26, 30, 36], [7, 19, 25, 31, 37], [8, 10, 20, 26, 32], [7, 9, 17, 27, 31],
                [10, 18, 28, 32, 40], [11, 23, 27, 33, 41], [12, 14, 24, 28, 34], [11, 13, 21, 29, 33],
                [14, 22, 29, 34, 44], [15, 17, 35, 37, 30], [16, 18, 32, 36, 38], [19, 21, 31, 39, 41],
                [20, 22, 34, 40, 42], [23, 24, 33, 43, 44], [15, 16, 25, 35, 36], [17, 19, 27, 37, 39],
                [18, 20, 26, 38, 40], [21, 23, 29, 41, 43], [22, 24, 28, 42, 44], [25, 30, 37, 45, 47],
                [16, 26, 30, 38, 46], [17, 25, 31, 35, 47], [26, 32, 36, 46, 48], [27, 31, 41, 49, 51],
                [20, 28, 32, 42, 50], [21, 27, 33, 39, 51], [28, 34, 40, 50, 52], [29, 33, 44, 53, 54],
                [24, 29, 34, 43, 54], [35, 46, 47, 55, 56], [36, 38, 45, 48, 56], [35, 37, 45, 49, 55],
                [38, 46, 50, 56, 58], [39, 47, 51, 55, 57], [40, 42, 48, 52, 58], [39, 41, 49, 53, 57],
                [42, 50, 54, 58, 59], [43, 51, 54, 57, 59], [43, 44, 52, 53, 59], [45, 47, 49, 56, 57],
                [45, 46, 48, 55, 58], [49, 51, 53, 55, 59], [48, 50, 52, 56, 59], [52, 53, 54, 57, 58],
            ].iter().map(Into::into).collect(),
            Self::SnubIcosidodecahedronCcw => [
                [1, 2, 5, 6, 7], [0, 3, 7, 9, 11], [0, 4, 6, 8, 10], [1, 4, 11, 13, 14],
                [2, 3, 10, 12, 14], [0, 6, 7, 15, 16], [0, 2, 5, 8, 16], [0, 1, 5, 9, 17],
                [2, 6, 10, 18, 20], [1, 7, 11, 17, 19], [2, 4, 8, 12, 20], [1, 3, 9, 13, 21],
                [4, 10, 14, 22, 24], [3, 11, 14, 21, 23], [3, 4, 12, 13, 24], [5, 16, 25, 30, 35],
                [5, 6, 15, 26, 30], [7, 9, 19, 25, 31], [8, 20, 26, 32, 38], [9, 17, 27, 31, 39],
                [8, 10, 18, 28, 32], [11, 13, 23, 27, 33], [12, 24, 28, 34, 42], [13, 21, 29, 33, 43],
                [12, 14, 22, 29, 34], [15, 17, 31, 35, 37], [16, 18, 30, 36, 38], [19, 21, 33, 39, 41],
                [20, 22, 32, 40, 42], [23, 24, 34, 43, 44], [15, 16, 26, 35, 36], [17, 19, 25, 37, 39],
                [18, 20, 28, 38, 40], [21, 23, 27, 41, 43], [22, 24, 29, 42, 44], [15, 25, 30, 37, 45],
                [26, 30, 38, 46, 48], [25, 31, 35, 45, 47], [18, 26, 32, 36, 48], [19, 27, 31, 41, 49],
                [28, 32, 42, 50, 52], [27, 33, 39, 49, 51], [22, 28, 34, 40, 52], [23, 29, 33, 44, 53],
                [29, 34, 43, 53, 54], [35, 37, 46, 47, 55], [36, 45, 48, 55, 56], [37, 45, 49, 55, 57],
                [36, 38, 46, 50, 56], [39, 41, 47, 51, 57], [40, 48, 52, 56, 58], [41, 49, 53, 57, 59],
                [40, 42, 50, 54, 58], [43, 44, 51, 54, 59], [44, 52, 53, 58, 59], [45, 46, 47, 56, 57],
                [46, 48, 50, 55, 58], [47, 49, 51, 55, 59], [50, 52, 54, 56, 59], [51, 53, 54, 57, 58],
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
            Self::TruncatedDodecahedron => vec![3, 10],
            Self::TruncatedIcosahedron => vec![5, 6],
            Self::Rhombicosidodecahedron => vec![3, 4, 5],
            Self::TruncatedIcosidodecahedron => vec![4, 6, 10],
            Self::SnubIcosidodecahedronCw => vec![3, 5],
            Self::SnubIcosidodecahedronCcw => vec![3, 5],
        }
    }
}

/// Handles common code for an isogonal decagon with alternating side lengths.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct IsogonalDecagon<C>
where C: Float + FloatConst
{
    top: C,
    bottom: C,
}

impl<C> IsogonalDecagon<C>
where C: Float + FloatConst
{
    /// Creates an isogonal decagon with `top` and `bottom` lengths.
    pub fn new(top: C, bottom: C) -> Self {
        Self { top, bottom }
    }

    /// Numbers that are repeatedly needed: 1, 2, 5.
    fn basis() -> (C, C, C) {
        let f1 = C::one();
        let f2 = f1 + f1;

        (f1, f2, f2 + f2 + f1)
    }

    /// The exterior angle of a regular decagon.
    fn gradual() -> C {
        let (_, _, f5) = Self::basis();

        C::PI() / f5
    }

    /// Twice the exterior angle of a regular decagon.
    fn steep() -> C {
        Self::gradual() + Self::gradual()
    }

    /// Height of a regular pentagon inscribed within the isogonal decagon.
    /// Its vertices bisect the `self.top` length edges. Its center is the center of the decagon.
    fn pentagon_height(&self) -> C {
        let (f1, f2, f5) = Self::basis();

        f1 / f2 * ((self.top + self.bottom) * (f5 + f2 * f5.sqrt()).sqrt() - self.top * Self::gradual().sin())
    }

    /// The x-projection of the center to the end of the top edge.
    pub fn top_width(&self) -> C {
        let (f1, f2, _) = Self::basis();

        f1 / f2 * self.top
    }

    /// The distance from the center to the top midpoint.
    pub fn top_height(&self) -> C {
        let (f1, f2, f5) = Self::basis();

        // The artificial error here is to match `Polygonal`'s `radius() / height()` for `f64`.
        (f1 - f1 / f5.sqrt() - f1 / f2 * C::epsilon()) * self.pentagon_height()
    }

    /// The x-projection from the center to the bottom end of the upper gradual edge.
    pub fn upper_width(&self) -> C {
        self.top_width() + self.bottom * Self::gradual().cos()
    }

    /// The y-projection from the center to the bottom end of the upper gradual edge.
    pub fn upper_height(&self) -> C {
        self.top_height() - self.bottom * Self::gradual().sin()
    }

    /// The x-projection from the center to the intersection of the steep edges.
    pub fn middle_width(&self) -> C {
        (self.top + self.bottom) * Self::gradual().cos()
    }

    /// The signed y-projection from the center to the intersection of the steep edges.
    /// Positive is above the center, negative below.
    pub fn middle_height(&self) -> C {
        let (_, f2, _) = Self::basis();

        if self.top / self.bottom < f2 * f2 * Self::gradual().cos() {
            self.upper_height() - self.top * Self::steep().sin()
        } else {
            self.bottom * Self::steep().sin() - self.lower_height()
        }
    }

    /// The x-projection from the center to the top end of the lower gradual edge.
    pub fn lower_width(&self) -> C {
        self.bottom_width() + self.top * Self::gradual().cos()
    }

    /// The y-projection from the center to the top end of the lower gradual edge.
    pub fn lower_height(&self) -> C {
        self.bottom_height() - self.top * Self::gradual().sin()
    }

    /// The x-projection from the center to the end of the bottom edge.
    pub fn bottom_width(&self) -> C {
        let (f1, f2, _) = Self::basis();

        f1 / f2 * self.bottom
    }

    /// The distance from the center to the bottom midpoint.
    pub fn bottom_height(&self) -> C {
        let (f1, f2, f5) = Self::basis();

        f1 / f5.sqrt() * self.pentagon_height() + f1 / f2 * self.top * Self::gradual().sin()
    }

    /// The distance between two parallel anti-aligned copies of the same isogonal decagon.
    /// The closest vertices in the same quadrant may be non-adjacent,
    /// but have a squared distance of `length_squared`.
    pub fn anti_distance(&self, length_squared: C) -> C {
        let width_diff = self.top_width() - self.bottom_width();
        let height_diff = self.top_height() - self.bottom_height();

        (length_squared - width_diff.powi(2) - height_diff.powi(2)).sqrt()
    }

    /// The distance between two parallel aligned isogonal decagons
    /// which are adjacent on their top vertices.
    pub fn top_distance(&self, other: Self) -> C {
        let width_diff = self.top_width() - other.top_width();
        let height_diff = self.top_height() - other.top_height();

        (C::one() - width_diff.powi(2) - height_diff.powi(2)).sqrt()
    }

    /// The distance between two parallel aligned isogonal decagons
    /// which are adjacent on their middle vertices.
    pub fn middle_distance(&self, other: Self) -> C {
        let width_diff = self.middle_width() - other.middle_width();
        let height_diff = self.middle_height() - other.middle_height();

        (C::one() - width_diff.powi(2) - height_diff.powi(2)).sqrt()
    }
}

/// Returns a closure that rotates then translates a vector around and along a given axis.
fn twist_and_shift<C>(angle: C, displacement: C) -> impl Fn([C; 3], [C; 3]) -> [C; 3]
where C: Float
{
    move |axis: [C; 3], vector: [C; 3]| {
        let rotation = rotation_axis(vector, axis, angle);
        [
            rotation[0] + displacement * axis[0],
            rotation[1] + displacement * axis[1],
            rotation[2] + displacement * axis[2],
        ]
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
        assert_eq!(solid.vertex_count(), make_shape(solid).vertices().len());
    }

    #[test]
    fn truncated_tetrahedron_faces() {
        let solid = ArchimedeanSolid::TruncatedTetrahedron;
        assert_eq!(solid.faces().len(), 8);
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
        assert_eq!(solid.vertex_count(), make_shape(solid).vertices().len());
    }

    #[test]
    fn cuboctahedron_faces() {
        let solid = ArchimedeanSolid::Cuboctahedron;
        assert_eq!(solid.faces().len(), 14);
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
        assert_eq!(solid.vertex_count(), make_shape(solid).vertices().len());
    }

    #[test]
    fn truncated_hexahedron_faces() {
        let solid = ArchimedeanSolid::TruncatedHexahedron;
        assert_eq!(solid.faces().len(), 14);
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
        assert_eq!(solid.vertex_count(), make_shape(solid).vertices().len());
    }

    #[test]
    fn truncated_octahedron_faces() {
        let solid = ArchimedeanSolid::TruncatedOctahedron;
        assert_eq!(solid.faces().len(), 14);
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
        assert_eq!(solid.vertex_count(), make_shape(solid).vertices().len());
    }

    #[test]
    fn rhombicuboctahedron_faces() {
        let solid = ArchimedeanSolid::Rhombicuboctahedron;
        assert_eq!(solid.faces().len(), 26);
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
        assert_eq!(solid.vertex_count(), make_shape(solid).vertices().len());
    }

    #[test]
    fn truncated_cuboctahedron_faces() {
        let solid = ArchimedeanSolid::TruncatedCuboctahedron;
        assert_eq!(solid.faces().len(), 26);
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
        assert_eq!(solid.vertex_count(), make_shape(solid).vertices().len());
    }

    #[test]
    fn snub_cuboctahedron_cw_faces() {
        let solid = ArchimedeanSolid::SnubCuboctahedronCw;
        assert_eq!(solid.faces().len(), 38);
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
        assert_eq!(solid.vertex_count(), make_shape(solid).vertices().len());
    }

    #[test]
    fn snub_cuboctahedron_ccw_faces() {
        let solid = ArchimedeanSolid::SnubCuboctahedronCcw;
        assert_eq!(solid.faces().len(), 38);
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
        assert_eq!(solid.vertex_count(), make_shape(solid).vertices().len());
    }

    #[test]
    fn icosidodecahedron_faces() {
        let solid = ArchimedeanSolid::Icosidodecahedron;
        assert_eq!(solid.faces().len(), 32);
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

    #[test]
    fn truncated_dodecahedron_vertices() {
        let solid = ArchimedeanSolid::TruncatedDodecahedron;
        assert_eq!(solid.vertex_count(), make_shape(solid).vertices().len());
    }

    #[test]
    fn truncated_dodecahedron_faces() {
        let solid = ArchimedeanSolid::TruncatedDodecahedron;
        assert_eq!(solid.faces().len(), 32);
    }

    #[test]
    fn truncated_dodecahedron_centered() {
        equidistant(make_shape(ArchimedeanSolid::TruncatedDodecahedron).vertices());
    }

    #[test]
    fn truncated_dodecahedron_edges() {
        let solid = ArchimedeanSolid::TruncatedDodecahedron;
        let shape = make_shape(solid);
        let vertices = shape.vertices();

        for i in 0..solid.vertex_count() {
            for j in solid.edges()[i].iter().map(Clone::clone).filter(|&x| x > i) {
                distance_neighbour(1., vertices, i, j);
            }
        }
    }

    #[test]
    fn truncated_icosahedron_vertices() {
        let solid = ArchimedeanSolid::TruncatedIcosahedron;
        assert_eq!(solid.vertex_count(), make_shape(solid).vertices().len());
    }

    #[test]
    fn truncated_icosahedron_faces() {
        let solid = ArchimedeanSolid::TruncatedIcosahedron;
        assert_eq!(solid.faces().len(), 32);
    }

    #[test]
    fn truncated_icosahedron_centered() {
        equidistant(make_shape(ArchimedeanSolid::TruncatedIcosahedron).vertices());
    }

    #[test]
    fn truncated_icosahedron_edges() {
        let solid = ArchimedeanSolid::TruncatedIcosahedron;
        let shape = make_shape(solid);
        let vertices = shape.vertices();

        for i in 0..solid.vertex_count() {
            for j in solid.edges()[i].iter().map(Clone::clone).filter(|&x| x > i) {
                distance_neighbour(1., vertices, i, j);
            }
        }
    }

    #[test]
    fn rhombicosidodecahedron_vertices() {
        let solid = ArchimedeanSolid::Rhombicosidodecahedron;
        assert_eq!(solid.vertex_count(), make_shape(solid).vertices().len());
    }

    #[test]
    fn rhombicosidodecahedron_faces() {
        let solid = ArchimedeanSolid::Rhombicosidodecahedron;
        assert_eq!(solid.faces().len(), 62);
    }

    #[test]
    fn rhombicosidodecahedron_centered() {
        equidistant(make_shape(ArchimedeanSolid::Rhombicosidodecahedron).vertices());
    }

    #[test]
    fn rhombicosidodecahedron_edges() {
        let solid = ArchimedeanSolid::Rhombicosidodecahedron;
        let shape = make_shape(solid);
        let vertices = shape.vertices();

        for i in 0..solid.vertex_count() {
            for j in solid.edges()[i].iter().map(Clone::clone).filter(|&x| x > i) {
                distance_neighbour(1., vertices, i, j);
            }
        }
    }

    #[test]
    fn truncated_icosidodecahedron_vertices() {
        let solid = ArchimedeanSolid::TruncatedIcosidodecahedron;
        assert_eq!(solid.vertex_count(), make_shape(solid).vertices().len());
    }

    #[test]
    fn truncated_icosidodecahedron_faces() {
        let solid = ArchimedeanSolid::TruncatedIcosidodecahedron;
        assert_eq!(solid.faces().len(), 62);
    }

    #[test]
    fn truncated_icosidodecahedron_centered() {
        equidistant(make_shape(ArchimedeanSolid::TruncatedIcosidodecahedron).vertices());
    }

    #[test]
    fn truncated_icosidodecahedron_edges() {
        let solid = ArchimedeanSolid::TruncatedIcosidodecahedron;
        let shape = make_shape(solid);
        let vertices = shape.vertices();

        for i in 0..solid.vertex_count() {
            for j in solid.edges()[i].iter().map(Clone::clone).filter(|&x| x > i) {
                distance_neighbour(1., vertices, i, j);
            }
        }
    }

    #[test]
    fn snub_icosidodecahedron_cw_vertices() {
        let solid = ArchimedeanSolid::SnubIcosidodecahedronCw;
        assert_eq!(solid.vertex_count(), make_shape(solid).vertices().len());
    }

    #[test]
    fn snub_icosidodecahedron_cw_faces() {
        let solid = ArchimedeanSolid::SnubIcosidodecahedronCw;
        assert_eq!(solid.faces().len(), 92);
    }

    #[test]
    fn snub_icosidodecahedron_cw_centered() {
        equidistant(make_shape(ArchimedeanSolid::SnubIcosidodecahedronCw).vertices());
    }

    #[test]
    fn snub_icosidodecahedron_cw_edges() {
        let solid = ArchimedeanSolid::SnubIcosidodecahedronCw;
        let shape = make_shape(solid);
        let vertices = shape.vertices();

        for i in 0..solid.vertex_count() {
            for j in solid.edges()[i].iter().map(Clone::clone).filter(|&x| x > i) {
                distance_neighbour(1., vertices, i, j);
            }
        }
    }

    #[test]
    fn snub_icosidodecahedron_ccw_vertices() {
        let solid = ArchimedeanSolid::SnubIcosidodecahedronCcw;
        assert_eq!(solid.vertex_count(), make_shape(solid).vertices().len());
    }

    #[test]
    fn snub_icosidodecahedron_ccw_faces() {
        let solid = ArchimedeanSolid::SnubIcosidodecahedronCcw;
        assert_eq!(solid.faces().len(), 92);
    }

    #[test]
    fn snub_icosidodecahedron_ccw_centered() {
        equidistant(make_shape(ArchimedeanSolid::SnubIcosidodecahedronCcw).vertices());
    }

    #[test]
    fn snub_icosidodecahedron_ccw_edges() {
        let solid = ArchimedeanSolid::SnubIcosidodecahedronCcw;
        let shape = make_shape(solid);
        let vertices = shape.vertices();

        for i in 0..solid.vertex_count() {
            for j in solid.edges()[i].iter().map(Clone::clone).filter(|&x| x > i) {
                distance_neighbour(1., vertices, i, j);
            }
        }
    }
}

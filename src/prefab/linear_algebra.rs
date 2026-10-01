use num_traits::{Float, zero};
use crate::shapes::configuration::Orientation;

/// Returns the normal vector of the plane and the indices in winding order.
///
/// Requires origin is not in the plane.
///
/// # Panics
///
/// May panic if `unoriented` has size less than three, or indices refer to invalid entries in `vertices`.
pub(super) fn oriented_plane<C>(
    vertices: &[[C; 3]],
    unoriented: &[usize],
    orientation: Orientation,
) -> ([C; 3], [usize; 3]) where C: Float {
    let a1 = vertices[unoriented[1]][0] - vertices[unoriented[0]][0];
    let b1 = vertices[unoriented[1]][1] - vertices[unoriented[0]][1];
    let c1 = vertices[unoriented[1]][2] - vertices[unoriented[0]][2];
    let a2 = vertices[unoriented[2]][0] - vertices[unoriented[1]][0];
    let b2 = vertices[unoriented[2]][1] - vertices[unoriented[1]][1];
    let c2 = vertices[unoriented[2]][2] - vertices[unoriented[1]][2];
    let a = b1*c2 - c1*b2;
    let b = c1*a2 - a1*c2;
    let c = a1*b2 - b1*a2;
    let mag = (a*a + b*b + c*c).sqrt();
    let a = a / mag;
    let b = b / mag;
    let c = c / mag;
    let d = a*vertices[unoriented[0]][0] + b*vertices[unoriented[0]][1] + c*vertices[unoriented[0]][2];

    (
        if d > zero() {
            [a, b, c]
        } else {
            [-a, -b, -c]
        },
        if (d > zero()) == (orientation.is_ccw() == orientation.is_right()) {
            [unoriented[0], unoriented[1], unoriented[2]]
        } else {
            [unoriented[0], unoriented[2], unoriented[1]]
        },
    )
}

/// Returns the length of the difference vector.
#[inline]
pub(super) fn magnitude_diff<C>(minuend: [C; 3], subtrahend: [C; 3]) -> C
where C: Float
{
    let x = minuend[0] - subtrahend[0];
    let y = minuend[1] - subtrahend[1];
    let z = minuend[2] - subtrahend[2];

    (x * x + y * y + z * z).sqrt()
}

/// Returns the square of the vector's magnitude.
#[inline]
pub(super) fn magnitude_squared<C>(vertex: [C; 3]) -> C
where C: Float
{
    dot(vertex, vertex)
}

/// Rotates a vector around the X axis.
pub(super) fn rotation_x<C>(vertex: [C; 3], angle: C) -> [C; 3]
where C: Float
{
    [
        vertex[0],
        angle.cos() * vertex[1] - angle.sin() * vertex[2],
        angle.sin() * vertex[1] + angle.cos() * vertex[2],
    ]
}

/// Rotates a vector around the Y axis.
pub(super) fn rotation_y<C>(vertex: [C; 3], angle: C) -> [C; 3]
where C: Float
{
    [
        angle.sin() * vertex[2] + angle.cos() * vertex[0],
        vertex[1],
        angle.cos() * vertex[2] - angle.sin() * vertex[0],
    ]
}

/// Rotates a vector around the Z axis.
pub(super) fn rotation_z<C>(vertex: [C; 3], angle: C) -> [C; 3]
where C: Float
{
    [
        angle.cos() * vertex[0] - angle.sin() * vertex[1],
        angle.sin() * vertex[0] + angle.cos() * vertex[1],
        vertex[2],
    ]
}

pub(super) fn vector<C>(from: [C; 3], to: [C; 3]) -> [C; 3]
where C: Float
{
    [to[0] - from[0], to[1] - from[1], to[2] - from[2]]
}

/// Returns the dot product of two vectors.
pub(super) fn dot<C>(first: [C; 3], second: [C; 3]) -> C
where C: Float
{
    first[0] * second[0] + first[1] * second[1] + first[2] * second[2]
}

/// Tests if a subset of vertices is planar.
pub(super) fn is_coplanar<C>(vertices: &[[C; 3]], indices: &[usize]) -> bool
where C: Float + std::ops::AddAssign
{
    // Obviously.
    if indices.len() <= 3 { return true; }

    let f0 = C::zero();
    let mut dot_xx = f0;
    let mut dot_xy = f0;
    let mut dot_xz = f0;
    let mut dot_yy = f0;
    let mut dot_yz = f0;
    let mut dot_zz = f0;

    let base = vertices[indices[0]];
    // V^T * V.
    for &index in indices.iter().skip(1) {
        let vector = vector(base, vertices[index]);

        dot_xx += vector[0] * vector[0];
        dot_xy += vector[0] * vector[1];
        dot_xz += vector[0] * vector[2];
        dot_yy += vector[1] * vector[1];
        dot_yz += vector[1] * vector[2];
        dot_zz += vector[2] * vector[2];
    }

    // Characteristic polynomial.
    let trace = dot_xx + dot_yy + dot_zz;
    let minor_00 = dot_yy * dot_zz - dot_yz * dot_yz;
    let minor_01 = dot_xy * dot_zz - dot_xz * dot_yz;
    let minor_02 = dot_xy * dot_yz - dot_yy * dot_xz;
    let minor_11 = dot_xx * dot_zz - dot_xz * dot_xz;
    let minor_22 = dot_xx * dot_yy - dot_xy * dot_xy;
    let principal = minor_00 + minor_11 + minor_22;
    let determinant = dot_xx * minor_00 - dot_xy * minor_01 + dot_xz * minor_02;

    let f1 = C::one();
    let f2 = f1 + f1;
    let f3 = f2 + f1;
    let guess = f0 - determinant / principal;
    let least = guess
        - (guess.powi(3) - trace * guess.powi(2) + principal * guess - determinant)
        / (f3 * guess.powi(2) - f2 * trace * guess + principal);

    least / trace <= C::epsilon()
}

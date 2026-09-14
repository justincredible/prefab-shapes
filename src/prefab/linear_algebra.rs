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

/// Returns the right-hand cross product of two vectors.
pub(super) fn cross<C>(left: [C; 3], right: [C; 3]) -> [C; 3]
where C: Float
{
    [
        left[1] * right[2] - left[2] * right[1],
        left[2] * right[0] - left[0] * right[2],
        left[0] * right[1] - left[1] * right[0],
    ]
}

/// Tests if a subset of vertices is planar.
pub(super) fn is_planar<C>(vertices: &[[C; 3]], indices: &[usize]) -> bool
where C: Float
{
    let normal = cross(
        vector(vertices[indices[0]], vertices[indices[1]]),
        vector(vertices[indices[0]], vertices[indices[indices.len() - 1]]),
    );

    for i in indices {
        for j in indices.iter().filter(|&j| j > i) {
            if dot(normal, vector(vertices[*i], vertices[*j])) > C::epsilon() {
                return false;
            }
        }
    }

    true
}

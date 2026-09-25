use std::collections::HashSet;

use num_traits::{cast, Float, FloatConst, NumCast, one, Unsigned, zero};

use crate::shapes::{Configuration, Shape, Shaper, ShapingError};
use super::linear_algebra::{is_coplanar, oriented_plane};

/// Represents a regular polyhedron with optional tessellation.
pub(super) trait Polyhedral {
    /// Cartesian coordinates of polyhedral vertices and render-assisting vertices
    fn vertices<C>(&self) -> Vec<[C; 3]>
    where C: Float + FloatConst;

    /// Returns a copy of the edge lists of each polyhedral vertex.
    fn edges(&self) -> Vec<Vec<usize>>;

    /// Returns the numbers of vertices per face.
    fn vertices_per_face(&self) -> Vec<usize>;

    /// Returns the number of polyhedral vertices.
    fn vertex_count(&self) -> usize {
        self.edges().len()
    }

    /// Returns the faces of the polyhedron.
    fn faces(&self) -> HashSet<Vec<usize>> {
        platonic_solid(self)
    }

    /// Returns a list of triangle strips that cover the polyhedron, if defined.
    fn strips(&self) -> Option<Vec<Vec<usize>>> {
        None
    }
}

/// Find all faces of a `Polyhedral` that can be enumerated by a DFS for cycles.
pub(super) fn platonic_solid(solid: &(impl Polyhedral + ?Sized)) -> HashSet<Vec<usize>> {
    let mut faces = HashSet::new();
    let edges = solid.edges();

    for i in 0..solid.vertex_count() {
        for j in solid.vertices_per_face() {
            find_face(&mut faces, &edges, j, vec![i]);
        }
    }

    let vertices = solid.vertices::<f64>();
    faces.into_iter()
        .filter(|face| is_coplanar(&vertices, face))
        .collect()
}

/// Recursive helper function which finds a vertex's face via DFS and adds it to the result set.
fn find_face(faces: &mut HashSet<Vec<usize>>, edges: &Vec<Vec<usize>>, target: usize, mut current: Vec<usize>) {
    let previous = current[current.len()-1];
    if current.len() == target {
        if edges[previous].contains(&current[0]) {
            current.sort();
            faces.insert(current);
        }
    } else if current.len() < target {
        for i in edges[previous].iter().map(Clone::clone).filter(|x| !current.contains(x)) {
            let mut next = current.clone();
            next.push(i);
            find_face(faces, edges, target, next);
        }
    }
}

impl<T, C, I> Shaper<C, I> for T
where
    T: Polyhedral,
    C: Float + FloatConst,
    I: Copy + NumCast + Unsigned,
{
    fn shape(&self, config: Configuration) -> Result<Shape<C, I>, ShapingError> {
        let mut vertices: Vec<[C; 3]> = self.vertices();

        if config.orientation.is_left() {
            for vertex in &mut vertices {
                vertex[2] = vertex[2].neg();
            }
        }

        let mut i = Vec::with_capacity(vertices.len());
        i.push(zero());
        i.push(one());
        for index in 2..vertices.len() {
            i.push(cast::<_, I>(index).ok_or(ShapingError::IndexOverflow)?);
        }

        if config.prefer_strips && let Some(index_strips) = self.strips() {
            let lookup = |index| if config.orientation.is_ccw() {
                i[index]
            } else {
                i[self.vertex_count() - 1 - index]
            };
            let mut strips = vec![];
            for strip in index_strips {
                strips.push(strip.into_iter().map(lookup).collect());
            }

            Shape::as_strips(vertices, strips)
        } else {
            let mut normals = vec![];
            let mut indices = vec![];
            for face in self.faces() {
                let (normal, triangle) = oriented_plane(&vertices, &face, config.orientation);
                let mut iterator: Vec<_> = triangle.into();
                for i in 0..face.len() - 3 {
                    iterator = iterator.into_iter()
                        .chain(oriented_plane(&vertices, &face[i+1..], config.orientation).1)
                        .collect();
                }
                for index in iterator {
                    indices.push(i[index]);
                }
                let tpf = self.vertices_per_face()[0] - 2;
                let least = self.vertices_per_face().iter().map(|v| v - 2).fold(tpf, |mut a, mut b| loop {
                    let m = a.min(b);
                    let r = a.max(b) % m;
                    if r == 0 {
                        break m;
                    }
                    a = m;
                    b = r;
                });
                let limit = (face.len() - 2) / least;
                for _var in 1 ..= limit {
                    normals.push(normal);
                }
            }

            if config.generate_normals {
                Shape::with_normals(vertices, normals, indices)
            } else {
                Shape::without_normals(vertices, indices)
            }
        }
    }
}

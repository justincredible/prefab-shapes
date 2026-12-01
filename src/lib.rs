pub mod shapes;
pub use shapes::{Shape, Shaper};
pub mod prefab;
pub use prefab::{
    archimedean_solid,
    kepler_poinsot,
    platonic_solid,
    polygon,
    prism,
    pyramid,
    wedge,
};

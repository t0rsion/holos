//! Python tuple records shared by binding modules.

pub(crate) type Bars = Vec<(usize, f64, f64)>;
pub(crate) type ScalarClassRecord = (
    String,
    String,
    usize,
    f64,
    Option<f64>,
    u32,
    f64,
    Vec<(usize, usize, u32)>,
    String,
    String,
);
pub(crate) type Explained = (Bars, Vec<ScalarClassRecord>);
pub(crate) type CocycleRows = Vec<(usize, usize, i64)>;
pub(crate) type PersistentClassInput = (
    f64,
    Option<f64>,
    u32,
    f64,
    CocycleRows,
    (String, String, usize, String, String),
    (f64, Option<f64>, u32, f64),
);
pub(crate) type CircularCoordinateRecord = (Vec<f64>, u32, u64, f64, f64, usize, Vec<(usize, u32)>);
pub(crate) type CircularResult = (
    Vec<u8>,
    CircularCoordinateRecord,
    String,
    usize,
    Option<CircularCoordinateRecord>,
);
pub(crate) type CriticalRecord = (Vec<usize>, f64, Option<(Vec<usize>, f64)>);
pub(crate) type FixedCohomologyRecord = (String, Vec<usize>, Vec<(String, Vec<(Vec<usize>, u32)>)>);
pub(crate) type CohomologyRelationRecord = (
    usize,
    usize,
    usize,
    usize,
    usize,
    usize,
    usize,
    bool,
    Vec<(Vec<(String, u32)>, Vec<(String, u32)>)>,
);
pub(crate) type ExplicitRecord = (Vec<u8>, Bars, Vec<usize>, Vec<usize>);

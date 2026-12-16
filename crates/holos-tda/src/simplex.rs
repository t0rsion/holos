//! A simplex in the reduction: a filtration diameter and a combinadic index.
//! The engine unranks the index to recover the vertices on demand.

#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Simplex {
    pub(crate) diameter: f64,
    pub(crate) index: u64,
}

impl Simplex {
    /// Sort key for simplices of one dimension. Ascending key order is the
    /// filtration order: smaller diameter first and, at equal diameter,
    /// larger index first.
    ///
    /// The cohomology engine pops its pivots in this order (the heap order of
    /// `HeapEntry`) and reduces its columns in the reverse order
    /// (`Engine::assemble`). The dim-0 walk takes edges in this order.
    ///
    /// The diameter must be finite and not negative. Its bits then order as a
    /// `u64` exactly as `f64::total_cmp` orders the value, and the
    /// complemented index turns ascending index into descending. One `u128`
    /// comparison replaces a two-field comparator.
    #[inline]
    pub(crate) fn filtration_key(self) -> u128 {
        debug_assert!(self.diameter.is_finite() && self.diameter.is_sign_positive());
        ((self.diameter.to_bits() as u128) << 64) | (!self.index) as u128
    }
}

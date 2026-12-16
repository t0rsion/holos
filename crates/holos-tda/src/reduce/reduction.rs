use crate::distances::Distances;
use crate::field::{Coeffs, Entry};
use crate::simplex::Simplex;
use crate::{Bar, Diagram};

use super::model::{Capture, SerialReduction};
use super::{Engine, Pivots, RawH1Class, RawH1Term};

impl<'a, C: Coeffs + Sync, D: Distances + Sync> Engine<'a, C, D> {
    /// Reduce the dim-d columns serially against implicit (d+1)-rows.
    pub(crate) fn reduce_dimension(
        &self,
        columns: &[Simplex],
        dim: usize,
        prev_pivots: &Pivots,
        diagram: &mut Diagram,
    ) -> Pivots {
        self.reduce_dimension_impl(columns, dim, prev_pivots, diagram, Capture::None)
    }

    pub(super) fn reduce_dimension_impl(
        &self,
        columns: &[Simplex],
        dim: usize,
        prev_pivots: &Pivots,
        diagram: &mut Diagram,
        capture: Capture<'_>,
    ) -> Pivots {
        let mut state = SerialReduction::new(columns.len(), capture);
        for (col_pos, &column) in columns.iter().enumerate() {
            let pivot = self.reduce_column(
                column,
                dim,
                &mut state.work,
                |index| state.pivots.contains_key(&index),
                |index| {
                    let &(coeff, pos) = state.pivots.get(&index)?;
                    let span = state.offsets[pos]..state.offsets[pos + 1];
                    Some((coeff, columns[pos], &state.entries[span]))
                },
            );
            match pivot {
                Some(p) => self.record_paired_column(column, p, col_pos, dim, diagram, &mut state),
                None => self.record_zero_column(column, dim, prev_pivots, diagram, &mut state),
            }
            state.offsets.push(state.entries.len());
        }
        state.pivots
    }

    fn record_paired_column(
        &self,
        column: Simplex,
        pivot: Entry,
        col_pos: usize,
        dim: usize,
        diagram: &mut Diagram,
        state: &mut SerialReduction<'_>,
    ) {
        self.emit_pair(column, pivot.diameter, dim, diagram);
        state
            .pivots
            .insert(self.ops.index(pivot), (self.ops.coeff(pivot), col_pos));
        let start = state.entries.len();
        self.drain_into(&mut state.work.reduction, &mut state.entries);
        if let Capture::H1(classes) = &mut state.capture {
            self.record_h1_class(
                column,
                Some(self.ops.simplex(pivot)),
                &state.entries[start..],
                classes,
            );
        }
    }

    fn record_zero_column(
        &self,
        column: Simplex,
        dim: usize,
        prev_pivots: &Pivots,
        diagram: &mut Diagram,
        state: &mut SerialReduction<'_>,
    ) {
        let is_prior_death = !self.params.use_clearing && prev_pivots.contains_key(&column.index);
        if is_prior_death {
            return;
        }
        diagram.bars.push(Bar {
            dim,
            birth: column.diameter,
            death: f64::INFINITY,
        });
        match &mut state.capture {
            Capture::H1(classes) => {
                let terms = self.column_terms(&mut state.work);
                self.record_h1_class(column, None, terms, classes);
            }
            Capture::EssentialZ2(slots) => {
                if let Some(indices) = slots.next() {
                    indices.push(column.index);
                    while let Some(term) = self.ops.pop_pivot(&mut state.work.reduction) {
                        indices.push(self.ops.index(term));
                    }
                }
            }
            Capture::None => {}
        }
    }

    fn record_h1_class(
        &self,
        leading: Simplex,
        death: Option<Simplex>,
        reduction: &[Entry],
        classes: &mut Vec<RawH1Class>,
    ) {
        let (death_value, scale) = match death {
            Some(death) if death.diameter > leading.diameter => {
                (death.diameter, previous_float(death.diameter))
            }
            Some(_) => return,
            None => (
                f64::INFINITY,
                self.effective_threshold.min(self.dist.max_distance()),
            ),
        };
        let mut terms = Vec::with_capacity(reduction.len() + 1);
        terms.push(RawH1Term {
            simplex: leading,
            coefficient: 1,
        });
        terms.extend(reduction.iter().map(|&entry| RawH1Term {
            simplex: self.ops.simplex(entry),
            coefficient: self.ops.coeff(entry),
        }));
        classes.push(RawH1Class {
            bar: Bar {
                dim: 1,
                birth: leading.diameter,
                death: death_value,
            },
            scale,
            birth: leading,
            death,
            terms,
        });
    }

    /// Record the finite bar of a birth/death pair. A zero-persistence pair
    /// (`death == birth`) emits no bar.
    pub(crate) fn emit_pair(&self, column: Simplex, death: f64, dim: usize, diagram: &mut Diagram) {
        if death > column.diameter {
            diagram.bars.push(Bar {
                dim,
                birth: column.diameter,
                death,
            });
        }
    }
}

/// Largest finite floating-point value below a positive value. Persistent
/// deaths are positive because zero-persistence pairs are omitted.
fn previous_float(value: f64) -> f64 {
    debug_assert!(value > 0.0 && !value.is_nan());
    f64::from_bits(value.to_bits() - 1)
}

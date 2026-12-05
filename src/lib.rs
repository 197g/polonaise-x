//! A solver for exact-cover problems.
//!
//! The solver is an implementation based on Knuth's Algorithm X, using the Dancing Links technique.
//! This is in essence a technique of backtracking recursion with a space efficient representation
//! of the stack in each partial solution. Supports:
//!
//! - Extraction of multiple solutions.
//! - Optional constraints that must be covered *at most* once.
//! - Bounded iteration times.
//! - Selection of rows that must appear in all yielded solutions.
//! - Compatible with `no_std` environments.
#![deny(missing_docs)]

#![no_std]
extern crate alloc;

pub mod small_x;
// FIXME: typed wrapper, creating the indexmap dynamically and remapping all row/column indices in
// the interface to instead use either `Borrow<Eq + Hash>` or `Equivalent` or just `indexmap` as a
// crate directly? Harder question is how to make that ergonomic while also having those multiple
// implementations underneath.

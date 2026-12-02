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

#![no_std]
extern crate alloc;

pub mod small_x;

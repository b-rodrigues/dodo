//! Stata Power, Precision, and Sample-Size (PSS) commands.

pub mod common;
pub mod dispatch;
pub mod math;
pub mod methods_basic;
pub mod methods_extra;
pub mod logistic;
pub mod parse;
pub mod result;

#[cfg(test)]
mod tests;

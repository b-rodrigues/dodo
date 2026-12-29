//! Mata language engine: lexer, parser, evaluator, classes, `moptimize`, and the
//! Stata interface functions. See `src/interpreter/mata_host.rs` for the bridge to
//! the Stata interpreter.

mod builtins;
mod interp;
mod lexer;
mod moptimize;
mod ops;
mod parser;
mod stata_if;
mod value;

pub(crate) use builtins::{bivariate_normal_cdf, svd_decomp};
pub use interp::{Host, Mata};
pub use moptimize::{ascent_direction, sym_neg_inv_constrained, MoptEq, MoptState};
pub use value::{ext_missing, is_miss, miss_str, Mat, SMat, Value, MISSING};

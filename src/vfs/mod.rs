// Declare submodules - each implementation gets its own file
pub mod manual;

// Re-export commonly used functions
pub use manual::create_uniform_c22_virtual_field;

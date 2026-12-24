//! The command line, a program on top of the library: `main.rs` only starts it.

mod check;
mod fit;
mod laws;
mod materials;
mod options;
mod points;
mod print;
mod read;
mod report;
mod scalar;
mod sources;
mod write;

use std::error::Error;
use std::process::ExitCode;

use self::fit::run;
use self::options::{USAGE, parse_args};
use self::sources::{dataset_list, datasets};

pub(super) fn main() -> ExitCode {
    let options = match parse_args(std::env::args().skip(1)) {
        Ok(Some(options)) => options,
        Ok(None) => {
            return match datasets() {
                Ok(known) => {
                    print!("{USAGE}\n{}", dataset_list(&known));
                    ExitCode::SUCCESS
                }
                Err(message) => {
                    eprint!("{USAGE}\nerror: {message}\n");
                    ExitCode::from(2)
                }
            };
        }
        Err(message) => {
            eprintln!("error: {message}\n(see --help)");
            return ExitCode::from(2);
        }
    };
    let result = rayon::ThreadPoolBuilder::new()
        .num_threads(options.threads)
        .build()
        .map_err(Into::into)
        .and_then(|pool| {
            // Errors cross the pool boundary as text: Box<dyn Error> is not Send.
            pool.install(|| run(&options).map_err(|e| e.to_string()))
                .map_err(Into::<Box<dyn Error>>::into)
        });
    match result {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("error: {error}");
            ExitCode::FAILURE
        }
    }
}

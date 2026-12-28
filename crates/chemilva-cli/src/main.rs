use chemilva_cli::{ghs, mixture, regulatory, sds};
use clap::{Parser, Subcommand};

#[derive(Parser, Debug)]
#[command(
    name = "chemilva",
    version,
    about = "Offline SDS, GHS and chemical regulation checks (not a compliance decision)"
)]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand, Debug)]
enum Command {
    /// Evaluate sourced mixture concentrations and reviewed rule conditions offline.
    Mixture(mixture::Options),
    /// Validate or roundtrip structured sixteen-section SDS JSON offline.
    Sds {
        #[command(flatten)]
        options: sds::Options,
        /// Report each area separately; exit 0 passed, 1 failed, 3 needs review.
        #[arg(long)]
        detailed: bool,
    },
    /// Look up published GHS classification and label evidence offline.
    Ghs(ghs::Options),
    /// Look up and search HS and Japanese statistical codes (not a classification).
    #[cfg(feature = "hs")]
    Hs {
        #[command(subcommand)]
        command: chemilva_cli::hs::Command,
    },
    /// Screen Japan's chemical regulatory list offline (not a compliance decision).
    Regulatory(regulatory::Options),
    /// Generate, convert, validate and render MHLW-format SDS documents (from sdsforge).
    #[cfg(feature = "mhlw")]
    Mhlw {
        #[command(subcommand)]
        command: chemilva_cli::mhlw::Commands,
    },
}

fn main() {
    let result = match Cli::parse().command {
        Command::Mixture(o) => mixture::run(o),
        Command::Sds {
            options,
            detailed: false,
        } => sds::run(options),
        Command::Sds {
            options,
            detailed: true,
        } => match sds::run_detailed(options) {
            Ok(status) => std::process::exit(status),
            Err(e) => Err(e),
        },
        Command::Ghs(o) => ghs::run(o),
        #[cfg(feature = "hs")]
        Command::Hs { command } => chemilva_cli::hs::run(command),
        Command::Regulatory(o) => regulatory::run(o),
        // `sdsforge` exit codes: 1 for failures, not this binary's 2.
        #[cfg(feature = "mhlw")]
        Command::Mhlw { command } => {
            if let Err(error) = chemilva_cli::mhlw::run(command) {
                eprintln!("Error: {error:?}");
                std::process::exit(1);
            }
            Ok(())
        }
    };
    if let Err(error) = result {
        eprintln!("chemilva: {error}");
        std::process::exit(2);
    }
}

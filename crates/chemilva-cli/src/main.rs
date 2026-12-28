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
    /// Screen Japan's chemical regulatory list offline (not a compliance decision).
    Regulatory(regulatory::Options),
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
        Command::Regulatory(o) => regulatory::run(o),
    };
    if let Err(error) = result {
        eprintln!("chemilva: {error}");
        std::process::exit(2);
    }
}

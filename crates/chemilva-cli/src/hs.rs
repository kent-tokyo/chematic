use chemilva_hs::{Code, Date, Direction, Estimator, Product, Table};
use clap::{Args, Subcommand, ValueEnum};
use std::path::PathBuf;

#[derive(ValueEnum, Debug, Clone, Copy)]
pub enum Flow {
    Import,
    Export,
}

#[derive(Args, Debug)]
pub struct TableOptions {
    /// Japan's import tariff or export statistical schedule.
    #[arg(long, value_enum, default_value = "import")]
    direction: Flow,
    #[arg(long)]
    as_of: Date,
}

#[derive(Subcommand, Debug)]
pub enum Command {
    /// Show a chapter, heading, subheading or nine-digit code.
    Lookup {
        /// For example 29.14, 2914.11 or 2914.11-000.
        code: Code,
        #[command(flatten)]
        table: TableOptions,
    },
    /// Propose candidates for a product described in JSON (not a ruling).
    Suggest {
        /// Product JSON file, or - for stdin.
        input: PathBuf,
    },
    /// Search descriptions in Japanese or English.
    Search {
        text: String,
        #[arg(long, default_value_t = 20)]
        limit: usize,
        #[command(flatten)]
        table: TableOptions,
    },
}

fn load(flow: Flow) -> Result<Table, String> {
    Table::japan(match flow {
        Flow::Import => Direction::Import,
        Flow::Export => Direction::Export,
    })
    .map_err(|e| e.to_string())
}

pub fn run(command: Command) -> Result<(), String> {
    let text = match command {
        Command::Lookup { code, table } => {
            serde_json::to_string_pretty(&load(table.direction)?.lookup(&code, &table.as_of))
        }
        Command::Suggest { input } => {
            let path = (input.as_os_str() != "-").then_some(&input);
            let json = crate::read_limited_input(path, crate::MAX_INPUT_BYTES)?;
            let product: Product = serde_json::from_str(&json).map_err(|e| e.to_string())?;
            let estimator = Table::japan(product.direction)
                .and_then(Estimator::new)
                .map_err(|e| e.to_string())?;
            serde_json::to_string_pretty(&estimator.suggest(&product).map_err(|e| e.to_string())?)
        }
        Command::Search { text, limit, table } => serde_json::to_string_pretty(
            &load(table.direction)?
                .search(&text, &table.as_of, limit)
                .map_err(|e| e.to_string())?,
        ),
    }
    .map_err(|e| e.to_string())?;
    crate::write_output(None, &(text + "\n"))
}

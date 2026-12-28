use chemilva_hs::{Code, Date, Direction, Table};
use clap::{Args, Subcommand, ValueEnum};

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
        Command::Search { text, limit, table } => serde_json::to_string_pretty(
            &load(table.direction)?
                .search(&text, &table.as_of, limit)
                .map_err(|e| e.to_string())?,
        ),
    }
    .map_err(|e| e.to_string())?;
    crate::write_output(None, &(text + "\n"))
}

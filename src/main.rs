use clap::Parser;
use log::{debug, error, info};
use panplexity::*;
use rayon::prelude::*;
use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::Write;
use std::path::Path as FilePath;

fn parse_window_size(value: &str) -> Result<usize, String> {
    let parsed: usize = value
        .parse()
        .map_err(|_| "window size must be a positive integer".to_string())?;
    if parsed == 0 {
        Err("window size must be greater than zero".into())
    } else {
        Ok(parsed)
    }
}


#[derive(Parser)]
#[command(author, version, about, long_about = None)]
struct Args {
    /// Input GFA file
    #[arg(short = 'i', long = "input-gfa")]
    input_gfa: String,

    /// Window size for complexity calculation
    #[arg(
        short = 'w',
        long = "window-size",
        default_value = "100",
        value_parser = parse_window_size
    )]
    window_size: usize,

    /// Threshold for low-complexity regions (number or "auto")
    #[arg(short = 't', long = "threshold", default_value = "auto")]
    threshold: String,

    /// IQR multiplier for automatic threshold (default: 1.5, use with threshold "auto")
    #[arg(long = "iqr-multiplier", default_value = "1.5")]
    iqr_multiplier: f64,

    /// Complexity measure type: "linguistic" or "entropy" (default: "linguistic")
    #[arg(long, default_value = "linguistic")]
    complexity: String,

    /// K-mer size (used with linguistic complexity)
    #[arg(
        short = 'k',
        long = "k-mer",
        default_value_t = 16,
        value_parser = clap::value_parser!(u8).range(1..=31),
        conflicts_with = "step_size"
    )]
    k: u8,

    /// Step size for sliding window (used with entropy complexity)
    #[arg(
        short = 's',
        long = "step-size",
        default_value = "50",
        conflicts_with = "k"
    )]
    step_size: usize,

    /// Distance threshold for merging close ranges
    #[arg(short = 'd', long = "distance", default_value = "100")]
    merge_threshold: usize,

    /// Output annotated GFA file
    #[arg(short = 'o', long = "output-gfa")]
    output_gfa: Option<String>,

    /// Output BED file with low-complexity ranges
    #[arg(short = 'b', long = "bed")]
    bed: Option<String>,

    /// Output CSV file for Bandage node coloring (Node,Colour format)
    #[arg(short = 'c', long = "csv")]
    csv: Option<String>,

    /// Output boolean mask file: 1 if node is not annotated, 0 if annotated
    #[arg(short = 'm', long = "mask")]
    mask: Option<String>,

    /// Output weights file: node_id and its associated complexity/entropy weight
    #[arg(long = "weights")]
    weights: Option<String>,

    /// Verbosity level (0: errors only, 1: errors and info, 2: debug, 3: trace)
    #[arg(short = 'v', long = "verbose", default_value = "1")]
    verbose: u8,

    /// Number of threads to use for parallel processing
    #[arg(long = "threads", default_value_t = 4)]
    threads: usize,
}

fn main() -> std::io::Result<()> {
    let args = Args::parse();

    // Initialize logger with verbosity level
    let log_level = match args.verbose {
        0 => "error",
        1 => "info",
        2 => "debug",
        _ => "trace",
    };

    env_logger::Builder::from_env(env_logger::Env::default().default_filter_or(log_level)).init();

    rayon::ThreadPoolBuilder::new()
        .num_threads(args.threads.max(1))
        .build_global()
        .expect("failed to initialize rayon thread pool");

    // Check that at least one output format is specified
    if args.output_gfa.is_none()
        && args.bed.is_none()
        && args.csv.is_none()
        && args.mask.is_none()
        && args.weights.is_none()
    {
        error!(
            "At least one output format must be specified (--output-gfa, --bed, --csv, --mask, or --weights)"
        );
        std::process::exit(1);
    }

    // Validate complexity type
    if args.complexity != "linguistic" && args.complexity != "entropy" {
        error!("complexity must be either 'linguistic' or 'entropy'");
        std::process::exit(1);
    }

    if args.complexity == "linguistic" && usize::from(args.k) >= args.window_size {
        error!("window size must be greater than k-mer length");
        std::process::exit(1);
    }

    // Validate threshold argument
    let is_auto_threshold = args.threshold == "auto";
    if !is_auto_threshold && args.threshold.parse::<f64>().is_err() {
        error!("Threshold must be a number or 'auto'");
        std::process::exit(1);
    }

    let input_file = FilePath::new(&args.input_gfa);
    let window_size = args.window_size;
    let is_linguistic = args.complexity == "linguistic";
    let need_weights = args.weights.is_some();
    let need_marked_nodes = args.output_gfa.is_some() || args.mask.is_some() || args.csv.is_some();
    let need_path_regions = args.output_gfa.is_some();
    let need_windows = args.bed.is_some();
    let need_region_calculations = need_marked_nodes || need_path_regions || need_windows;

    info!("Parsing GFA file...");
    let gfa = parse_gfa(input_file)?;

    info!("Analyzing {} paths...", gfa.paths.len());

    // First pass: compute complexity values for each path independently in parallel.
    let measure = if is_linguistic {
        Measure::Linguistic { k: args.k }
    } else {
        Measure::Entropy { step: args.step_size }
    };
    let path_results = path_complexities(&gfa, measure, window_size);

    let mut all_complexity_values = Vec::new();
    let mut path_complexity_data: HashMap<String, Vec<f64>> = HashMap::new();

    for (path, complexity) in gfa.paths.iter().zip(path_results) {
        let Some(complexity) = complexity else { continue };
        all_complexity_values.extend(complexity.iter().copied());
        path_complexity_data.insert(path.name.clone(), complexity);
    }

    // Determine threshold (either automatic or manual)
    let threshold = if is_auto_threshold {
        // Calculate automatic threshold
        if all_complexity_values.is_empty() {
            error!("No complexity values computed, cannot determine automatic threshold");
            std::process::exit(1);
        }

        let (q1, q3, iqr, auto_threshold) =
            calculate_iqr_threshold(&all_complexity_values, args.iqr_multiplier);

        info!("Automatic threshold calculation:");
        info!(
            "  Q1, Q3, IQR (Q3 - Q1), IQR multiplier: {:.4}, {:.4}, {:.4}, {:.4}",
            q1, q3, iqr, args.iqr_multiplier
        );
        info!(
            "  Using threshold: {:.4} ({:.4} - {:.4} * {:.4})",
            auto_threshold, q1, args.iqr_multiplier, iqr
        );

        auto_threshold
    } else {
        let manual_threshold = args.threshold.parse::<f64>().unwrap();
        info!("Using manual threshold: {:.4}", manual_threshold);
        manual_threshold
    };

    info!("Identifying low-complexity regions...");

    // Second pass: derive regions and node weights per path, again in parallel.
    let per_path_outputs: Vec<_> = gfa
        .paths
        .par_iter()
        .filter_map(|path| {
            let complexity = path_complexity_data.get(&path.name)?;

            let step_size = measure.step(window_size);

            let node_complexities = if need_weights {
                Some(map_complexity_to_nodes(
                    path,
                    &gfa.nodes,
                    complexity,
                    window_size,
                    step_size,
                ))
            } else {
                None
            };

            let (regions, windows) = if need_region_calculations {
                find_low_complexity_regions(
                    complexity,
                    threshold,
                    window_size,
                    step_size,
                    args.merge_threshold,
                )
            } else {
                (Vec::new(), Vec::new())
            };

            if need_region_calculations && !regions.is_empty() {
                debug!(
                    "  Path {}: Found {} low-complexity regions",
                    path.name,
                    regions.len()
                );
            }

            let marked = if need_marked_nodes && !regions.is_empty() {
                Some(map_regions_to_nodes(path, &gfa.nodes, &regions))
            } else {
                None
            };

            let stored_regions = if need_path_regions {
                regions
            } else {
                Vec::new()
            };
            let stored_windows = if need_windows { windows } else { Vec::new() };

            Some((
                path.name.clone(),
                node_complexities,
                stored_regions,
                stored_windows,
                marked,
            ))
        })
        .collect();

    let mut all_marked_nodes = HashSet::new();
    let mut path_regions = HashMap::new();
    let mut path_windows = HashMap::new();
    let mut all_node_weights: HashMap<String, Vec<f64>> = HashMap::new();

    // Merge per-path outputs into the global structures expected by downstream writers.
    for (name, node_complexities, regions, windows, marked) in per_path_outputs {
        if need_weights {
            if let Some(node_complexities) = node_complexities {
                for (node_id, complexities) in node_complexities {
                    all_node_weights
                        .entry(node_id)
                        .or_default()
                        .extend(complexities);
                }
            }
        }

        if let Some(marked_nodes) = marked {
            all_marked_nodes.extend(marked_nodes);
        }

        if need_path_regions && !regions.is_empty() {
            path_regions.insert(name.clone(), regions);
        }

        if need_windows && !windows.is_empty() {
            path_windows.insert(name, windows);
        }
    }

    info!("Marked {} nodes as low-complexity", all_marked_nodes.len());

    if let Some(output_gfa_path) = &args.output_gfa {
        info!("Writing annotated GFA...");
        let output_file = FilePath::new(output_gfa_path);
        annotate_gfa(&gfa, &all_marked_nodes, &path_regions, output_file)?;
        info!("Annotated GFA written to: {}", output_gfa_path);
    }

    if let Some(bed_file) = &args.bed {
        info!("Writing BED file with low-complexity regions...");
        write_bed_file(&path_windows, bed_file, &gfa.paths)?;
        info!("BED file written to: {}", bed_file);
    }

    if let Some(csv_file) = &args.csv {
        info!("Writing CSV file for Bandage node coloring...");
        write_csv_file(&all_marked_nodes, csv_file)?;
        info!("CSV file written to: {}", csv_file);
    }

    if let Some(mask_file) = &args.mask {
        info!("Writing boolean mask file...");
        write_mask_file(&gfa.nodes, &all_marked_nodes, mask_file)?;
        info!("Mask file written to: {}", mask_file);
    }

    if let Some(weights_file) = &args.weights {
        info!("Writing weights file...");
        write_weights_file(&gfa.nodes, &all_node_weights, weights_file)?;
        info!("Weights file written to: {}", weights_file);
    }

    info!("Done!");
    Ok(())
}

fn write_bed_file(
    path_windows: &HashMap<String, Vec<(usize, usize, f64)>>,
    bed_file: &str,
    paths: &[Path],
) -> std::io::Result<()> {
    let mut file = File::create(bed_file)?;

    for path in paths {
        if let Some(windows) = path_windows.get(&path.name) {
            for &(start, end, complexity) in windows.iter() {
                // Unified format: chrom start end complexity score strand
                writeln!(
                    file,
                    "{}\t{}\t{}\t{}\t0\t+",
                    path.name, start, end, complexity
                )?;
            }
        }
    }

    Ok(())
}

fn write_csv_file(marked_nodes: &HashSet<String>, csv_file: &str) -> std::io::Result<()> {
    let mut file = File::create(csv_file)?;

    // Write CSV header
    writeln!(file, "Node,Colour")?;

    // Write low-complexity nodes in red
    for node_id in marked_nodes {
        writeln!(file, "{},red", node_id)?;
    }

    Ok(())
}

fn write_mask_file(
    nodes: &HashMap<String, Node>,
    marked_nodes: &HashSet<String>,
    mask_file: &str,
) -> std::io::Result<()> {
    let mut file = File::create(mask_file)?;

    // Get sorted node IDs (assuming numeric IDs for proper ordering)
    let mut node_ids: Vec<&String> = nodes.keys().collect();
    node_ids.sort_by(|a, b| {
        // Try to parse as numbers first, fall back to string comparison
        match (a.parse::<i32>(), b.parse::<i32>()) {
            (Ok(a_num), Ok(b_num)) => a_num.cmp(&b_num),
            _ => a.cmp(b),
        }
    });

    // Write mask: 1 if NOT annotated (not low-complexity), 0 if annotated (low-complexity)
    for node_id in node_ids {
        let mask_value = if marked_nodes.contains(node_id) { 0 } else { 1 };
        writeln!(file, "{}", mask_value)?;
    }

    Ok(())
}

fn write_weights_file(
    nodes: &HashMap<String, Node>,
    node_weights: &HashMap<String, Vec<f64>>,
    weights_file: &str,
) -> std::io::Result<()> {
    let mut file = File::create(weights_file)?;

    // Get sorted node IDs (assuming numeric IDs for proper ordering)
    let mut node_ids: Vec<&String> = nodes.keys().collect();
    node_ids.sort_by(|a, b| {
        // Try to parse as numbers first, fall back to string comparison
        match (a.parse::<i32>(), b.parse::<i32>()) {
            (Ok(a_num), Ok(b_num)) => a_num.cmp(&b_num),
            _ => a.cmp(b),
        }
    });

    // Write node weights (one per line, row N for node ID N)
    for node_id in node_ids {
        let weight = if let Some(complexities) = node_weights.get(node_id) {
            if complexities.is_empty() {
                0.0
            } else {
                // Calculate mean complexity/entropy as the weight
                complexities.iter().sum::<f64>() / complexities.len() as f64
            }
        } else {
            // No complexity data for this node (e.g., not covered by any path)
            0.0
        };

        writeln!(file, "{}", weight)?;
    }

    Ok(())
}

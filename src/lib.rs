use flate2::read::GzDecoder;
use log::{debug, warn};
use noodles::bgzf::{io::Reader as BgzfReader, io::Writer as BgzfWriter};
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufReader, Read, Seek, SeekFrom, Write};
use std::path::Path as FilePath;

#[inline]
fn base_to_code(base: u8) -> u8 {
    match base {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        _ => 0,
    }
}

#[inline]
fn base_to_index(base: u8) -> usize {
    match base {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        _ => 4,
    }
}

#[inline]
fn fill_counts(counts: &mut [usize; 5], window: &[u8]) {
    counts.fill(0);
    for &base in window {
        counts[base_to_index(base)] += 1;
    }
}

// Function to calculate percentiles from sorted data
fn calculate_percentile(sorted_data: &[f64], percentile: f64) -> f64 {
    if sorted_data.is_empty() {
        return 0.0;
    }

    let index = (percentile / 100.0) * (sorted_data.len() - 1) as f64;
    let lower = index.floor() as usize;
    let upper = index.ceil() as usize;

    if lower == upper {
        sorted_data[lower]
    } else {
        let weight = index - lower as f64;
        sorted_data[lower] * (1.0 - weight) + sorted_data[upper] * weight
    }
}

// Function to calculate IQR and derive threshold
pub fn calculate_iqr_threshold(complexity_values: &[f64], iqr_multiplier: f64) -> (f64, f64, f64, f64) {
    if complexity_values.is_empty() {
        return (0.0, 0.0, 0.0, 0.0);
    }

    let mut sorted = complexity_values.to_vec();
    sorted.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));

    let q1 = calculate_percentile(&sorted, 25.0);
    let q3 = calculate_percentile(&sorted, 75.0);
    let iqr = q3 - q1;

    // Calculate threshold using Q1 - multiplier * IQR
    let threshold = q1 - iqr_multiplier * iqr;

    (q1, q3, iqr, threshold)
}

/// Q1, Q3, IQR and Q1 - multiplier * IQR over all windows; counts go through a histogram.
pub fn iqr_threshold(complexities: &[Option<Complexity>], iqr_multiplier: f64) -> (f64, f64, f64, f64) {
    let all = || complexities.iter().flatten();
    if all().any(|c| matches!(c, Complexity::Values(_))) {
        let values: Vec<f64> = all().flat_map(|c| (0..c.len()).map(move |i| c.value(i))).collect();
        return calculate_iqr_threshold(&values, iqr_multiplier);
    }
    let mut hist: Vec<u64> = Vec::new();
    let mut mult = 0.0;
    let mut add = |u: usize| {
        if u >= hist.len() {
            hist.resize(u + 1, 0);
        }
        hist[u] += 1;
    };
    for c in all() {
        match c {
            Complexity::Counts8(v, m) => (v.iter().for_each(|&u| add(usize::from(u))), mult = *m),
            Complexity::Counts32(v, m) => (v.iter().for_each(|&u| add(u as usize)), mult = *m),
            Complexity::Values(_) => unreachable!(),
        };
    }
    let n: u64 = hist.iter().sum();
    if n == 0 {
        return (0.0, 0.0, 0.0, 0.0);
    }
    // value at a rank of the sorted windows, as calculate_percentile
    let at = |rank: u64| {
        let mut seen = 0u64;
        let u = hist.iter().position(|&c| {
            seen += c;
            seen > rank
        });
        u.expect("rank below the number of windows") as f64 * mult
    };
    let percentile = |p: f64| {
        let index = (p / 100.0) * (n - 1) as f64;
        let (lower, upper) = (index.floor() as u64, index.ceil() as u64);
        if lower == upper {
            at(lower)
        } else {
            let weight = index - lower as f64;
            at(lower) * (1.0 - weight) + at(upper) * weight
        }
    };
    let (q1, q3) = (percentile(25.0), percentile(75.0));
    let iqr = q3 - q1;
    (q1, q3, iqr, q1 - iqr_multiplier * iqr)
}

// Shannon entropy complexity function
pub fn shannon_entropy_complexity(seq: &[u8], window_size: usize, step: usize) -> Vec<f64> {
    if seq.is_empty() || window_size == 0 {
        return Vec::new();
    }

    let seq_len = seq.len();
    if seq_len <= window_size {
        let mut counts = [0usize; 5];
        fill_counts(&mut counts, seq);
        return vec![entropy_from_counts(&counts, seq_len)];
    }

    let step = step.max(1);
    let mut results = Vec::with_capacity((seq_len.saturating_sub(window_size)) / step + 1);

    let mut counts = [0usize; 5];
    fill_counts(&mut counts, &seq[..window_size]);
    results.push(entropy_from_counts(&counts, window_size));

    if step >= window_size {
        let mut start = step;
        while start + window_size <= seq_len {
            fill_counts(&mut counts, &seq[start..start + window_size]);
            results.push(entropy_from_counts(&counts, window_size));
            start += step;
        }
        return results;
    }

    let mut start = 0;
    let mut end = window_size;
    while end + step <= seq_len {
        for &base in &seq[start..start + step] {
            counts[base_to_index(base)] -= 1;
        }
        for &base in &seq[end..end + step] {
            counts[base_to_index(base)] += 1;
        }
        start += step;
        end += step;
        results.push(entropy_from_counts(&counts, window_size));
    }

    results
}

fn entropy_from_counts(counts: &[usize; 5], window_len: usize) -> f64 {
    if window_len == 0 {
        return 0.0;
    }

    let mut entropy = 0.0;
    let total = window_len as f64;
    for &count in counts {
        if count != 0 {
            let p = count as f64 / total;
            entropy -= p * p.log2();
        }
    }
    entropy
}

/// Per-window complexity of a path: linguistic as distinct k-mer counts times a scale, entropy as values.
pub enum Complexity {
    Counts8(Vec<u8>, f64),
    Counts32(Vec<u32>, f64),
    Values(Vec<f64>),
}

impl Complexity {
    pub fn len(&self) -> usize {
        match self {
            Complexity::Counts8(c, _) => c.len(),
            Complexity::Counts32(c, _) => c.len(),
            Complexity::Values(v) => v.len(),
        }
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    #[inline]
    pub fn value(&self, i: usize) -> f64 {
        match self {
            Complexity::Counts8(c, mult) => c[i] as f64 * mult,
            Complexity::Counts32(c, mult) => c[i] as f64 * mult,
            Complexity::Values(v) => v[i],
        }
    }
}

// Linguistic complexity function (produces sliding window results)
pub fn linguistic_complexity(seq: &[u8], k: u8, w: usize) -> Complexity {
    let ku = usize::from(k);
    let theoretical_max = std::cmp::min(w + 1 - ku, 1 << (2 * ku));
    let mult = 1.0 / theoretical_max as f64;
    let n = seq.len() - w + 1;
    // distinct counts never exceed theoretical_max
    if theoretical_max <= usize::from(u8::MAX) {
        let mut res = Vec::with_capacity(n);
        distinct_kmers(seq, ku, w, |u| res.push(u as u8));
        Complexity::Counts8(res, mult)
    } else {
        let mut res = Vec::with_capacity(n);
        distinct_kmers(seq, ku, w, |u| res.push(u as u32));
        Complexity::Counts32(res, mult)
    }
}

// Distinct k-mers per w-base window (step 1)
fn distinct_kmers(seq: &[u8], k: usize, w: usize, mut emit: impl FnMut(usize)) {
    let mut kmers: Vec<u64> = Vec::with_capacity(seq.len() - k + 1);
    let mut kmer = 0u64;
    for &base in &seq[..k] {
        kmer = (kmer << 2) | u64::from(base_to_code(base));
    }
    kmers.push(kmer);
    let mask = (1u64 << (2 * k)) - 1;
    for &base in &seq[k..] {
        kmer = ((kmer << 2) | u64::from(base_to_code(base))) & mask;
        kmers.push(kmer);
    }

    let per_window = w - k + 1;
    let mut counts: FxHashMap<u64, u32> = FxHashMap::default();
    let mut unique = 0usize;

    // Initialize first window
    for &kmer in &kmers[..per_window] {
        let c = counts.entry(kmer).or_insert(0);
        unique += (*c == 0) as usize;
        *c += 1;
    }
    emit(unique);

    // Slide window
    for i in 0..(kmers.len() - per_window) {
        let c = counts.get_mut(&kmers[i]).expect("outgoing k-mer was counted");
        *c -= 1;
        unique -= (*c == 0) as usize;
        let c = counts.entry(kmers[i + per_window]).or_insert(0);
        unique += (*c == 0) as usize;
        *c += 1;
        emit(unique);
    }
}

#[derive(Clone)]
pub struct Node {
    pub sequence: String,
    pub length: usize,
}

#[derive(Clone)]
pub struct Path {
    pub name: String,
    pub nodes: Vec<(String, bool)>, // (node_id, is_forward)
}

pub struct GFA {
    pub nodes: HashMap<String, Node>,
    pub paths: Vec<Path>,
    pub edges: Vec<String>, // Store edge lines as-is
}

pub fn parse_gfa(filename: &FilePath) -> std::io::Result<GFA> {
    let mut file = File::open(filename)?;

    // Read magic bytes once to detect compression
    let mut magic_bytes = [0u8; 18];
    let mut read = 0usize;
    while read < magic_bytes.len() {
        let bytes = file.read(&mut magic_bytes[read..])?;
        if bytes == 0 {
            break;
        }
        read += bytes;
    }
    file.seek(SeekFrom::Start(0))?;

    // Select an appropriate reader (plain, gzip, or bgzip) without reopening the file.
    let reader: Box<dyn BufRead> = if read >= 2 && magic_bytes[0] == 0x1f && magic_bytes[1] == 0x8b
    {
        let is_bgzip = read >= 14
            && magic_bytes[2] == 0x08
            && magic_bytes[12] == b'B'
            && magic_bytes[13] == b'C';
        if is_bgzip {
            debug!("Using bgzip reader for bgzip compressed file");
            let bgzf_reader = BgzfReader::new(file);
            Box::new(BufReader::new(bgzf_reader))
        } else {
            debug!("Using standard gzip reader for gzip compressed file");
            let gz_decoder = GzDecoder::new(file);
            Box::new(BufReader::new(gz_decoder))
        }
    } else {
        debug!("Using uncompressed file reader");
        Box::new(BufReader::new(file))
    };

    // Parse segments, paths, and edges eagerly so later stages can work in-memory.
    let mut nodes = HashMap::new();
    let mut paths = Vec::new();
    let mut edges = Vec::new();

    for line in reader.lines() {
        let line = line?;
        let parts: Vec<&str> = line.split('\t').collect();

        match parts[0] {
            "S" => {
                // Segment/Node line
                let id = parts[1].to_string();
                let sequence = parts[2].to_string();
                let length = sequence.len();
                nodes.insert(id, Node { sequence, length });
            }
            "P" => {
                // Path line
                let name = parts[1].to_string();
                let path_str = parts[2];
                let mut path_nodes = Vec::new();

                for node_str in path_str.split(',') {
                    let is_forward = node_str.ends_with('+');
                    let node_id = node_str[..node_str.len() - 1].to_string();
                    path_nodes.push((node_id, is_forward));
                }

                paths.push(Path {
                    name,
                    nodes: path_nodes,
                });
            }
            "L" => {
                // Edge line - store as-is
                edges.push(line);
            }
            _ => {}
        }
    }

    Ok(GFA {
        nodes,
        paths,
        edges,
    })
}

pub fn reconstruct_path_sequence(path: &Path, nodes: &HashMap<String, Node>) -> Vec<u8> {
    let mut sequence = Vec::new();

    for (node_id, is_forward) in &path.nodes {
        if let Some(node) = nodes.get(node_id) {
            let node_seq = node.sequence.as_bytes();
            if *is_forward {
                sequence.extend_from_slice(node_seq);
            } else {
                // Reverse complement
                for &base in node_seq.iter().rev() {
                    let rc = match base {
                        b'A' | b'a' => b'T',
                        b'T' | b't' => b'A',
                        b'C' | b'c' => b'G',
                        b'G' | b'g' => b'C',
                        _ => base,
                    };
                    sequence.push(rc);
                }
            }
        }
    }

    sequence
}

pub fn find_low_complexity_regions(
    complexity: &Complexity,
    threshold: f64,
    window_size: usize,
    step_size: usize,
    merge_threshold: usize,
) -> (Vec<(usize, usize)>, Vec<(usize, usize, f64)>) {
    // Single pass merge: expand active region while scores stay below threshold, tracking mean on the fly.
    let mut merged_regions = Vec::new();
    let mut merged_windows = Vec::new();

    let mut current_start = 0usize;
    let mut current_end = 0usize;
    let mut sum = 0.0;
    let mut count = 0usize;
    let mut active = false;

    for i in 0..complexity.len() {
        let score = complexity.value(i);
        if score >= threshold {
            continue;
        }

        let start = if step_size == window_size {
            i
        } else {
            i * step_size
        };
        let end = start + window_size;

        if active && start <= current_end + merge_threshold {
            current_end = current_end.max(end);
            sum += score;
            count += 1;
        } else {
            if active {
                merged_regions.push((current_start, current_end));
                merged_windows.push((current_start, current_end, sum / count as f64));
            }
            active = true;
            current_start = start;
            current_end = end;
            sum = score;
            count = 1;
        }
    }

    if !active {
        return (Vec::new(), Vec::new());
    }

    merged_regions.push((current_start, current_end));
    merged_windows.push((current_start, current_end, sum / count as f64));

    (merged_regions, merged_windows)
}

pub fn map_regions_to_nodes(
    path: &Path,
    nodes: &HashMap<String, Node>,
    regions: &[(usize, usize)],
) -> HashSet<String> {
    let mut marked_nodes = HashSet::new();
    let mut current_pos = 0;

    for (node_id, _is_forward) in &path.nodes {
        if let Some(node) = nodes.get(node_id) {
            let node_start = current_pos;
            let node_end = current_pos + node.length;

            // Check if this node overlaps with any low-complexity region
            for &(region_start, region_end) in regions {
                if !(region_end < node_start || region_start >= node_end) {
                    marked_nodes.insert(node_id.clone());
                    break;
                }
            }

            current_pos = node_end;
        }
    }

    marked_nodes
}

pub fn map_complexity_to_nodes(
    path: &Path,
    nodes: &HashMap<String, Node>,
    complexity_values: &Complexity,
    window_size: usize,
    step_size: usize,
) -> HashMap<String, Vec<f64>> {
    let mut node_complexities: HashMap<String, Vec<f64>> = HashMap::new();
    let mut positions = Vec::with_capacity(path.nodes.len());
    let mut node_refs = Vec::with_capacity(path.nodes.len());
    let mut current_pos = 0usize;

    for (node_id, _is_forward) in &path.nodes {
        if let Some(node) = nodes.get(node_id) {
            let start = current_pos;
            let end = current_pos + node.length;
            positions.push((start, end));
            node_refs.push(node_id);
            current_pos = end;
        }
    }

    if positions.is_empty() || complexity_values.is_empty() {
        return node_complexities;
    }

    let mut values_per_node: Vec<Vec<f64>> = vec![Vec::new(); positions.len()];
    let mut leading_idx = 0usize;

    for idx in 0..complexity_values.len() {
        let value = complexity_values.value(idx);
        let window_start = if step_size == window_size {
            idx
        } else {
            idx * step_size
        };
        let window_end = window_start + window_size;

        while leading_idx < positions.len() && positions[leading_idx].1 <= window_start {
            leading_idx += 1;
        }

        let mut node_idx = leading_idx;
        while node_idx < positions.len() {
            let (node_start, node_end) = positions[node_idx];
            if node_start >= window_end {
                break;
            }
            if node_end > window_start {
                values_per_node[node_idx].push(value);
            }
            node_idx += 1;
        }
    }

    for (node_id, values) in node_refs.into_iter().zip(values_per_node.into_iter()) {
        if !values.is_empty() {
            node_complexities
                .entry(node_id.clone())
                .or_default()
                .extend(values);
        }
    }

    node_complexities
}

pub fn annotate_gfa(
    gfa: &GFA,
    marked_nodes: &HashSet<String>,
    path_regions: &HashMap<String, Vec<(usize, usize)>>,
    output_file: &FilePath,
) -> std::io::Result<()> {
    let file = File::create(output_file)?;

    // Check if output should be compressed based on file extension
    let should_compress = output_file
        .extension()
        .and_then(|ext| ext.to_str())
        .map(|ext| ext == "gz" || ext == "bgz")
        .unwrap_or(false);

    let mut writer: Box<dyn Write> = if should_compress {
        Box::new(BgzfWriter::new(file))
    } else {
        Box::new(file)
    };

    // Write nodes with annotations
    for (id, node) in &gfa.nodes {
        write!(writer, "S\t{}\t{}", id, node.sequence)?;
        if marked_nodes.contains(id) {
            write!(writer, "\tLC:i:1\tCL:z:red")?;
        }
        writeln!(writer)?;
    }

    // Write edges
    for edge in &gfa.edges {
        writeln!(writer, "{}", edge)?;
    }

    // Write paths with region annotations in comments
    for path in &gfa.paths {
        write!(writer, "P\t{}\t", path.name)?;
        let path_str: Vec<String> = path
            .nodes
            .iter()
            .map(|(id, forward)| format!("{}{}", id, if *forward { '+' } else { '-' }))
            .collect();
        write!(writer, "{}", path_str.join(","))?;

        // Add low-complexity regions as optional tags
        if let Some(regions) = path_regions.get(&path.name)
            && !regions.is_empty()
        {
            write!(writer, "\tLR:Z:")?;
            let region_strs: Vec<String> = regions
                .iter()
                .map(|(s, e)| format!("{}-{}", s, e))
                .collect();
            write!(writer, "{}", region_strs.join(","))?;
        }
        writeln!(writer)?;
    }

    Ok(())
}

/// Complexity measure: linguistic (k-mer size) or Shannon entropy (step size).
#[derive(Clone, Copy)]
pub enum Measure {
    Linguistic { k: u8 },
    Entropy { step: usize },
}

impl Measure {
    /// Window start stride as used by the region functions (window index for linguistic).
    pub fn step(&self, window_size: usize) -> usize {
        match *self {
            Measure::Linguistic { .. } => window_size,
            Measure::Entropy { step } => step,
        }
    }
}

/// Complexity values per path, in path order; None for paths not longer than the window.
pub fn path_complexities(gfa: &GFA, measure: Measure, window_size: usize) -> Vec<Option<Complexity>> {
    gfa.paths
        .par_iter()
        .map(|path| {
            debug!("Processing path: {}", path.name);
            let sequence = reconstruct_path_sequence(path, &gfa.nodes);

            if sequence.len() <= window_size {
                warn!("  Path too short for window size, skipping");
                return None;
            }

            Some(match measure {
                Measure::Linguistic { k } => linguistic_complexity(&sequence, k, window_size),
                Measure::Entropy { step } => {
                    Complexity::Values(shannon_entropy_complexity(&sequence, window_size, step))
                }
            })
        })
        .collect()
}

/// Nodes overlapping a low-complexity region (windows below threshold, merged within merge_threshold bp).
pub fn low_complexity_nodes(
    gfa: &GFA,
    complexities: &[Option<Complexity>],
    measure: Measure,
    window_size: usize,
    threshold: f64,
    merge_threshold: usize,
) -> HashSet<String> {
    let step_size = measure.step(window_size);
    gfa.paths
        .par_iter()
        .zip(complexities)
        .filter_map(|(path, complexity)| {
            let (regions, _) = find_low_complexity_regions(
                complexity.as_ref()?,
                threshold,
                window_size,
                step_size,
                merge_threshold,
            );
            Some(map_regions_to_nodes(path, &gfa.nodes, &regions))
        })
        .flatten()
        .collect()
}

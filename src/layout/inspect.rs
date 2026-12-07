use super::{bad, inputs, samples, Sample, Stream, SOURCES};
use clap::Parser;
use std::io::{self, Write};
use std::path::PathBuf;

#[derive(Parser)]
#[command(about = "Inspect panel separability without opening FASTQ files")]
struct Args {
    #[arg(long)]
    inputs: PathBuf,
    #[arg(long)]
    samples: PathBuf,
    /// Flag pairs at projected substitution distance <= 2 * errors.
    #[arg(long, default_value_t = 0)]
    errors: usize,
}

// Each mask denotes the possible true bases for a round's observed symbol.
fn partition(s: &Stream) -> io::Result<[u8; 4]> {
    let mut groups: Vec<_> = s
        .alphabet
        .iter()
        .copied()
        .filter(|m| *m != 0 && *m != 15)
        .collect();
    groups.sort_unstable();
    groups.dedup();
    if groups.contains(&1) && groups.contains(&2) && groups.contains(&4) && groups.contains(&8) {
        return Ok([1, 2, 4, 8]);
    }
    let mut out = [0; 4];
    for (i, group) in out.iter_mut().enumerate() {
        let mut matches = groups.iter().filter(|m| *m & (1 << i) != 0);
        *group = *matches
            .next()
            .ok_or_else(|| bad("inspect requires a complete round alphabet"))?;
        if matches.next().is_some() {
            return Err(bad("inspect requires disjoint nominal observation classes"));
        }
    }
    Ok(out)
}

#[derive(Default)]
struct Scenario {
    name: String,
    omit: Option<usize>,
    source: Option<usize>,
    loss: usize,
}

fn project(streams: &[Stream], sc: &Scenario) -> io::Result<[[u8; 16]; 4]> {
    let mut result = [[0; 16]; 4];
    for (i, out) in result.iter_mut().enumerate() {
        let mut classes = [15; 4];
        let mut available = false;
        for (r, s) in streams.iter().enumerate().filter(|(_, s)| s.source == i) {
            if sc.omit == Some(r) || sc.source == Some(i) {
                continue;
            }
            available = true;
            for (a, b) in classes.iter_mut().zip(partition(s)?) {
                *a &= b;
            }
        }
        if available {
            for (m, v) in out.iter_mut().enumerate().skip(1) {
                for (base, class) in classes.iter().enumerate() {
                    if m & (1 << base) != 0 {
                        *v |= class;
                    }
                }
            }
        }
    }
    Ok(result)
}

fn distance(a: &Sample, b: &Sample, map: &[[u8; 16]; 4], loss: usize) -> Option<usize> {
    let mut distance = 0;
    for (part, &src) in [0, 0, 1, 1, 2, 3].iter().enumerate() {
        if map[src][1] == 0 {
            continue;
        }
        let mut p = a.parts[part].as_slice();
        let mut q = b.parts[part].as_slice();
        if part == 0 {
            p = &p[p.len().min(loss)..];
            q = &q[q.len().min(loss)..];
        }
        if part >= 4 && !p.is_empty() && !q.is_empty() && p.len() != q.len() {
            return None;
        }
        let n = p.len().min(q.len());
        if part == 1 || part == 3 {
            p = &p[p.len() - n..];
            q = &q[q.len() - n..];
        }
        distance += p
            .iter()
            .zip(q)
            .filter(|(x, y)| map[src][**x as usize] & map[src][**y as usize] == 0)
            .count();
    }
    Some(distance)
}

pub fn run() -> io::Result<()> {
    let a = Args::parse_from(std::env::args_os().skip(1));
    let streams = inputs(&a.inputs, false)?;
    let panel = samples(&a.samples, &streams)?;
    let mut scenarios = vec![Scenario {
        name: "full".into(),
        ..Default::default()
    }];
    for (r, s) in streams.iter().enumerate() {
        scenarios.push(Scenario {
            name: format!("drop_round_{}_{}", r + 1, SOURCES[s.source]),
            omit: Some(r),
            ..Default::default()
        });
    }
    for (i, name) in SOURCES
        .iter()
        .enumerate()
        .filter(|(i, _)| streams.iter().any(|s| s.source == *i))
    {
        scenarios.push(Scenario {
            name: format!("drop_{name}"),
            source: Some(i),
            ..Default::default()
        });
    }
    for loss in [1, 2] {
        scenarios.push(Scenario {
            name: format!("R1_prefix_loss_{loss}"),
            loss,
            ..Default::default()
        });
    }
    let mut out = io::BufWriter::new(io::stdout().lock());
    writeln!(out, "scenario\trecord\tsample\tcompetitor\tdistance")?;
    for sc in scenarios {
        let map = project(&streams, &sc)?;
        let mut nearest = vec![None; panel.len()];
        for (i, x) in panel.iter().enumerate() {
            for (j, y) in panel[..i].iter().enumerate() {
                if x.name == y.name {
                    continue;
                }
                let Some(d) = distance(x, y, &map, sc.loss) else {
                    continue;
                };
                if d <= a.errors.saturating_mul(2) {
                    writeln!(
                        out,
                        "{}\t{}\t{}\t{}\t{d}",
                        sc.name,
                        if d == 0 { "collision" } else { "near" },
                        x.name,
                        y.name
                    )?;
                }
                for (row, other) in [(i, j), (j, i)] {
                    if nearest[row].is_none_or(|(old, _)| d < old) {
                        nearest[row] = Some((d, other));
                    }
                }
            }
        }
        for (i, neighbor) in nearest.iter().enumerate() {
            if let Some((d, j)) = neighbor {
                writeln!(
                    out,
                    "{}\tnearest\t{}\t{}\t{d}",
                    sc.name, panel[i].name, panel[*j].name
                )?;
            } else {
                writeln!(out, "{}\tnearest\t{}\t.\tNA", sc.name, panel[i].name)?;
            }
        }
    }
    out.flush()
}

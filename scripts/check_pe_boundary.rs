//! Standalone diagnostic: call the same PE boundary code used by the engine.
#[path = "../src/readthrough.rs"] mod readthrough;
fn main(){let adapter=b"AGATCGGAAGAGCTAGGCTA";let adapters=[Some(adapter.to_vec())];let mut seed=731u32;
for tail in [0usize,1,2,6,14]{let mut tally=[0;4];for n in [24,40,64]{for _ in 0..100{let mut fragment:Vec<_>=(0..n).map(|_|{seed=seed.wrapping_mul(1664525).wrapping_add(1013904223);b"ACGT"[(seed>>30) as usize]}).collect(); // Natural adapter-like sequence belongs to the insert, even when there is a real tail.
fragment[6..14].copy_from_slice(&adapter[..8]);let mut mate:Vec<_>=fragment.iter().rev().map(|&x|match x{b'A'=>b'T',b'C'=>b'G',b'G'=>b'C',_=>b'A'}).collect();fragment.extend_from_slice(&adapter[..tail]);mate.extend_from_slice(&adapter[..tail]);let result=readthrough::boundary(&fragment,&mate,adapter.len(),&adapters);let idx=match result{Some(v) if v==n=>0,Some(v) if v<n=>1,Some(_)=>2,None=>3};tally[idx]+=1;}}
println!("tail={tail} exact={} overtrim={} undertrim={} no_decision={}",tally[0],tally[1],tally[2],tally[3]);}}

//! Measures exact span construction separately from STEP parsing and fitting.

use std::hint::black_box;
use std::io::{self, Write};
use std::time::Instant;

use catallax_import::{Surface, read_step};
use catallax_numbers::{Decider, with_operation_budget};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = std::env::args_os().skip(1);
    let input = args
        .next()
        .ok_or("usage: span_polynomials STEP [--coefficients]")?;
    let dump = match args.next() {
        None => false,
        Some(flag) if flag == "--coefficients" && args.next().is_none() => true,
        _ => return Err("usage: span_polynomials STEP [--coefficients]".into()),
    };
    let source = read_step(&std::fs::read(input)?)
        .map_err(|refusal| format!("STEP recognition refused: {refusal:?}"))?;
    let (face, spline) = source
        .named_faces()
        .filter_map(|(_, face)| match &face.surface {
            Surface::BSpline(spline) => Some((face, &spline.geometry)),
            _ => None,
        })
        .max_by_key(|(_, spline)| {
            spline
                .knots()
                .map(|axis| axis.windows(2).filter(|pair| pair[0] < pair[1]).count())
                .into_iter()
                .product::<usize>()
        })
        .ok_or("no recognized B-spline faces")?;
    let mut dec = Decider::default();
    let (surface, _) = with_operation_budget(u64::MAX, || spline.to_surface(&mut dec));
    let surface = surface?;
    let spans = surface.span_indices().count();
    eprintln!(
        "face={} degrees={:?} spans={spans}",
        face.name,
        spline.degrees()
    );

    let mut evaluator = surface.span_polynomial_evaluator();
    if dump {
        let mut out = io::BufWriter::new(io::stdout().lock());
        for span in surface.span_indices() {
            let polys = evaluator.evaluate(span, &dec)?;
            write!(out, "{span:?}")?;
            for poly in &polys {
                write!(
                    out,
                    " {:?}",
                    poly.rational().ok_or("non-rational coefficient")?.terms()
                )?;
            }
            writeln!(out)?;
        }
        out.flush()?;
    } else {
        let start = Instant::now();
        let (result, work) = with_operation_budget(u64::MAX, || {
            for span in surface.span_indices() {
                black_box(evaluator.evaluate(span, &dec)?);
            }
            Ok::<(), catallax_numbers::Refusal>(())
        });
        result?;
        println!(
            "seconds={:.6} work={}",
            start.elapsed().as_secs_f64(),
            work.used
        );
    }
    Ok(())
}

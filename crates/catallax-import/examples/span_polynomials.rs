//! Measures exact span construction separately from STEP parsing and fitting.

use std::ffi::OsString;
use std::hint::black_box;
use std::io::{self, Write};
use std::time::Instant;

use catallax_import::geometry_source::ParsedStep;
use catallax_numbers::{Decider, with_operation_budget};

const USAGE: &str = "usage: span_polynomials STEP SURFACE_ENTITY UNIT_CONTEXT [--coefficients]";

fn entity_id(arg: Option<OsString>) -> Result<u64, &'static str> {
    arg.and_then(|value| value.to_str()?.parse().ok())
        .ok_or(USAGE)
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = std::env::args_os().skip(1);
    let input = args.next().ok_or(USAGE)?;
    let entity = entity_id(args.next())?;
    let context = entity_id(args.next())?;
    let dump = match args.next() {
        None => false,
        Some(flag) if flag == "--coefficients" && args.next().is_none() => true,
        _ => return Err(USAGE.into()),
    };
    let mut dec = Decider::default();
    let bytes = std::fs::read(input)?;
    let (surface, _) = with_operation_budget(u64::MAX, || {
        let source = ParsedStep::read(&bytes, &mut dec)
            .map_err(|refusal| format!("STEP parse refused: {refusal:?}"))?;
        let length_mm = source
            .context_units(context, &mut dec)
            .map_err(|refusal| format!("STEP units refused: {refusal:?}"))?
            .length_mm
            .ok_or("context has no length unit")?;
        // This is the same carrier conversion used before native fitting.
        let spline = source
            .spline_surface(entity, &length_mm, &mut dec)
            .map_err(|refusal| format!("native spline conversion refused: {refusal:?}"))?;
        Ok::<_, Box<dyn std::error::Error>>(spline.to_surface(&mut dec)?)
    });
    let surface = surface?;
    let spans = surface.span_indices().count();
    eprintln!(
        "entity=#{entity} degrees={:?} spans={spans}",
        surface.degrees()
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

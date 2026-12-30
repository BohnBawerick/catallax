//! The final field stage of a finished body.
//!
//! A [`Stage`] is built from the body's recipe, the parameters of one terminal
//! field, a [`LatticeSpec`] or a [`GyroidSpec`], and the user's output settings. It
//! adds one field step that reads the body's result and makes that step the result.
//! Rebuild a stage from its body recipe when the body or output settings change.

use crate::grade::{GradeDef, check_distance};
use crate::{Plan, display::PreviewOptions, printing};
use catallax_features::ImportFiles;
use catallax_numbers::{Decider, Rational, Refusal, Sign};
use catallax_recipe::{
    Grade, GyroidKind, LatticeCell, Number, Operation, Pose, Recipe, RecipeError, Step, StepId,
};

/// The lattice the user chose. These survive returning before the lattice.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct LatticeSpec {
    /// The cell.
    pub cell: LatticeCell,
    /// Edge length of the cubic cell.
    pub size: Number,
    /// Places the cell grid.
    pub frame: Pose,
    /// Beam radius in millimetres, read at the query point. It controls density. A
    /// nonconstant grade needs endpoints of at most a quarter of the cell size
    /// and a slope of at most `1/2`.
    pub radius: Grade,
}

/// The gyroid the user chose. These survive returning before the gyroid.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct GyroidSpec {
    /// Length of one period.
    pub period: Number,
    /// The dimensionless level of the gyroid function that bounds the solid: a
    /// constant or a grade with endpoints in `[-1/4, 1/4]` and a slope of at most
    /// `1/10` per millimetre.
    pub level: Grade,
    /// Network or positive-level sheet; sheets reuse two exact networks.
    pub kind: GyroidKind,
    /// Places the gyroid. Only the part frame is supported.
    pub frame: Pose,
}

/// One terminal field a [`Stage`] can add to a body.
pub trait TerminalField {
    /// The preferred step id; a taken id gains a numeric suffix.
    const STEP: &'static str;
    /// Refuses parameters whose own definition is impossible.
    fn validate(&self) -> Result<(), Refusal>;
    /// The field step over `region`.
    fn operation(&self, region: StepId) -> Operation;
}

impl TerminalField for LatticeSpec {
    const STEP: &'static str = "lattice";
    fn validate(&self) -> Result<(), Refusal> {
        catallax_features::lattice::validate(&self.cell, self.size.value(), &self.radius)?;
        if let Grade::Distance {
            near, far, span, ..
        } = &self.radius
        {
            return check_lattice_distance(
                self.size.value(),
                [near.value(), far.value(), span.value()],
            );
        }
        let grade = GradeDef::compile(&self.radius, "lattice.impossible")?
            .expect("distance grades are validated above");
        crate::lattice::check_certified_radius(self.size.value(), &grade)
    }
    fn operation(&self, region: StepId) -> Operation {
        Operation::Lattice {
            region,
            cell: self.cell.clone(),
            size: self.size.clone(),
            frame: self.frame.clone(),
            radius: self.radius.clone(),
        }
    }
}

pub(crate) fn check_lattice_distance(
    size: &Rational,
    parameters: [&Rational; 3],
) -> Result<(), Refusal> {
    check_distance(
        parameters,
        [
            &Rational::zero(),
            &(size * &Rational::from_ratio(1, 4).unwrap()),
        ],
        &Rational::from_ratio(1, 2).unwrap(),
        ["lattice.impossible", "lattice.grade-range-unsupported"],
    )
}

impl TerminalField for GyroidSpec {
    const STEP: &'static str = "gyroid";
    fn validate(&self) -> Result<(), Refusal> {
        if self.kind == GyroidKind::Sheet {
            return crate::sheet::sides(self.period.value(), &self.level, &self.frame).map(|_| ());
        }
        if let Grade::Distance {
            faces,
            near,
            far,
            span,
        } = &self.level
            && !faces.is_empty()
        {
            catallax_features::lattice::validate_gyroid(self.period.value(), &self.level)?;
            return crate::gyroid::check_distance_grade(near.value(), far.value(), span.value());
        }
        crate::gyroid::Gyroid::certified(self.period.value(), &self.level, self.kind, &self.frame)
            .map(|_| ())
    }
    fn operation(&self, region: StepId) -> Operation {
        Operation::Gyroid {
            region,
            period: self.period.clone(),
            level: self.level.clone(),
            kind: self.kind,
            frame: self.frame.clone(),
        }
    }
}

/// The user's output settings. Only these two relax for a terminal field export.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Settings {
    /// Two-sided distance limit of the output in millimetres.
    pub accuracy: Rational,
    /// Smallest feature in millimetres the output is promised to keep.
    pub minimum_detail: Rational,
    /// Maximum candidate-grid and certificate cells visited across all attempts.
    pub max_cells: usize,
    /// Maximum mesh vertices.
    pub max_vertices: usize,
}
impl Settings {
    /// The print controls these settings select.
    pub fn print_options(&self) -> printing::Options {
        printing::Options {
            tolerance: self.accuracy.clone(),
            max_cells: self.max_cells,
            max_vertices: self.max_vertices,
        }
    }
}

/// What the export checked about its mesh. `Stage::export` returns an [`Output`] only
/// when every flag is true.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Verdict {
    /// Every edge has exactly two facets of opposite sense and every vertex link is a
    /// cycle.
    pub closed: bool,
    /// The surface is a closed 2-manifold on a conforming tetrahedral grid. Each cell is
    /// cut by one surface, or by two that meet in one line, so facets meet only along
    /// shared edges.
    pub non_self_intersecting: bool,
    /// The mesh has exactly one edge-connected component.
    pub connected: bool,
    /// The number of components found.
    pub components: usize,
    /// Proven two-sided distance bound of the output, in millimetres. Material or a gap
    /// thinner than the accuracy may be missing from a constant lattice or gyroid.
    pub max_deviation: Rational,
}

/// A certified terminal field mesh with its verdict.
#[derive(Clone, Debug)]
pub struct Output {
    mesh: printing::Mesh,
    verdict: Verdict,
    options: printing::Options,
}

impl Output {
    /// The certified geometry, borrowed without mutation.
    ///
    /// ```compile_fail,E0596
    /// use catallax_field::lattice_stage::Output;
    /// fn alter_then_label(output: Output) {
    ///     output.mesh().positions[0][0] += 1000.0;
    ///     let _ = output.labelled_stl();
    /// }
    /// ```
    pub fn mesh(&self) -> &printing::Mesh {
        &self.mesh
    }

    /// The checks bound to this output's immutable geometry.
    pub fn verdict(&self) -> &Verdict {
        &self.verdict
    }

    /// Writes this stage's certified mesh with the `catallax-print-stl/1` field label.
    /// The returned verdict includes the conservative metadata rounding.
    pub fn labelled_stl(self) -> Result<(Vec<u8>, Self), Refusal> {
        let Self {
            mesh,
            mut verdict,
            options,
        } = self;
        let (bytes, encoded) = printing::brep::field_output(mesh, &options)?.stl()?;
        verdict.max_deviation = encoded.mesh().max_deviation.clone();
        Ok((
            bytes,
            Self {
                mesh: encoded.into_field_mesh(),
                verdict,
                options,
            },
        ))
    }
}

/// Whether a result carries a proof at the user's settings.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Proof {
    /// A coarse display only. It is not the export and is not at the user's accuracy.
    Unproved,
}

/// A display of the terminal field shown before the export is proved.
#[derive(Clone, Debug)]
pub struct Preview {
    /// The coarse mesh. Its `max_deviation` is a sampling scale, not a proven
    /// distance bound or a statement about the export.
    pub mesh: printing::Mesh,
    /// Always [`Proof::Unproved`].
    pub proof: Proof,
}

impl Preview {
    /// Writes this unproved preview as an OBJ mesh with its proof status, producing
    /// version and manifest identifier in the header comments.
    pub fn write_obj(&self, out: &mut impl std::io::Write) -> std::io::Result<()> {
        self.mesh.write_unproved_obj(out)
    }
}

/// A body with its terminal field stage compiled.
#[derive(Clone, Debug)]
pub struct Stage<S = LatticeSpec> {
    body: Recipe,
    spec: S,
    settings: Settings,
    recipe: Recipe,
    lattice: StepId,
    plan: Plan,
}

impl<S: TerminalField> Stage<S> {
    /// Builds the stage over `body`, whose result is the finished body.
    ///
    /// Refusals: `lattice.cad-after-lattice` when the body already contains a
    /// lattice or gyroid, `lattice.settings` for non-positive accuracy, detail or
    /// limits, `lattice.impossible` or `gyroid.impossible` for impossible field
    /// parameters (including coincident grade anchors), `lattice.unsupported-grade`
    /// or `gyroid.unsupported` for a missing distance grade face set or an unsupported
    /// gyroid definition, `field.grade-face-coverage` for an unsupported distance
    /// grade region, `field.grade-face-missing` or `field.grade-face-ambiguous` when
    /// a reference has no unique resolution,
    /// `lattice.grade-range-unsupported` or `gyroid.grade-range-unsupported` for an
    /// endpoint or slope outside the certified range, and the field's own codes when
    /// the body cannot be compiled. A grade with equal endpoints is its constant.
    pub fn new(
        body: &Recipe,
        spec: S,
        settings: Settings,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        Self::new_with_files(body, &ImportFiles::new(), spec, settings, dec)
    }

    /// Builds the stage with immutable source bytes indexed by the body's saved hashes.
    /// The import operations are copied into the staged recipe with their placement,
    /// source selection and repair decisions. Import refusals come from the field plan.
    /// To change the output settings, recover the body with
    /// [`Self::return_before_lattice`] and pass the same files with the new settings.
    pub fn new_with_files(
        body: &Recipe,
        files: &ImportFiles<'_>,
        spec: S,
        settings: Settings,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        if body
            .steps
            .iter()
            .any(|s| matches!(s.op, Operation::Lattice { .. } | Operation::Gyroid { .. }))
        {
            return Err(Refusal::new(
                "lattice.cad-after-lattice",
                "the body already contains a terminal field; return before it to edit",
            ));
        }
        if settings.accuracy.sign() != Sign::Positive
            || settings.minimum_detail.sign() != Sign::Positive
            || settings.max_cells == 0
            || settings.max_vertices < 4
        {
            return Err(Refusal::new(
                "lattice.settings",
                "positive accuracy, minimum detail and cell limit, and at least four vertices required",
            ));
        }
        spec.validate()?;
        let lattice = (0..)
            .map(|n| match n {
                0 => S::STEP.to_string(),
                n => format!("{}-{n}", S::STEP),
            })
            .find_map(|name| {
                let id = StepId::new(&name).ok()?;
                body.step(&id).is_none().then_some(id)
            })
            .expect("an unused step id exists");
        let mut recipe = body.clone();
        recipe.steps.push(Step {
            id: lattice.clone(),
            op: spec.operation(body.result.clone()),
        });
        recipe.result = lattice.clone();
        let plan = Plan::compile_with_files_checked(&recipe, files, dec)?;
        Ok(Self {
            body: body.clone(),
            spec,
            settings,
            recipe,
            lattice,
            plan,
        })
    }

    /// The body recipe plus the field step, which is its result.
    pub fn recipe(&self) -> &Recipe {
        &self.recipe
    }
    /// The id of the field step.
    pub fn lattice_step(&self) -> &StepId {
        &self.lattice
    }
    /// The compiled field of the staged recipe.
    pub fn plan(&self) -> &Plan {
        &self.plan
    }
    /// The output settings.
    pub fn settings(&self) -> &Settings {
        &self.settings
    }

    /// Builds a coarse display from the terminal field alone, at the preview's own
    /// tolerance and limits rather than the settings'. Closedness and connectivity are
    /// not required of it. Nothing from the body's B-rep is used. Refusals are the
    /// print mesher's: `field.print-budget`, `field.print-grid`, `field.print-vertices`
    /// and `field.print-options`, plus the decider's deadline and cancellation outcomes.
    pub fn preview(&self, options: &PreviewOptions, dec: &mut Decider) -> Result<Preview, Refusal> {
        preview_plan(&self.plan, options, dec)
    }

    /// Builds the certified mesh at the settings' accuracy. The mesh is closed, free of
    /// self-intersection and connected, or the call refuses; nothing partial is
    /// returned. Refusals: `field.print-disconnected`, `field.print-unresolved` (also
    /// when the minimum detail forbids the refinement the boundary needs),
    /// `field.print-topology`, `field.print-budget`, `field.print-grid`,
    /// `field.print-vertices`, and the decider's deadline and cancellation outcomes.
    pub fn export(&self, dec: &mut Decider) -> Result<Output, Refusal> {
        let floor = &self.settings.minimum_detail * &Rational::from_ratio(1, 4).unwrap();
        let options = self.settings.print_options();
        let mesh = printing::conforming::mesh_or(
            &self.plan,
            &options,
            Some(&self.settings.minimum_detail),
            dec,
            |dec| {
                if options.tolerance < floor
                    || printing::graded(&self.plan)
                    || printing::has_imported_boundary(&self.plan)
                {
                    printing::certified::mesh(&self.plan, &options, &floor, dec)
                } else {
                    printing::mesh_plan_floor(&self.plan, &options, Some(&floor), dec)
                }
            },
        )?;
        let components = mesh.component_count();
        if components != 1 {
            return Err(Refusal::new(
                "field.print-disconnected",
                format!("the print output has {components} connected components, expected one"),
            ));
        }
        let verdict = Verdict {
            closed: true,
            non_self_intersecting: true,
            connected: true,
            components,
            max_deviation: mesh.max_deviation.clone(),
        };
        Ok(Output {
            mesh,
            verdict,
            options,
        })
    }

    /// Leaves the stage: the unchanged body recipe, with the field parameters and
    /// settings to put back after the body is edited.
    pub fn return_before_lattice(self) -> (Recipe, S, Settings) {
        (self.body, self.spec, self.settings)
    }
}

/// Appends nothing and reports whether a CAD step may follow `recipe`'s result.
/// A lattice or gyroid anywhere in a history makes every step that reads it a
/// CAD-after-lattice.
pub fn check_no_cad_after_lattice(recipe: &Recipe) -> Result<(), Refusal> {
    recipe.check_lattice_terminal().map_err(|e| match e {
        RecipeError::LatticeNotTerminal { step, lattice } => Refusal::new(
            "lattice.cad-after-lattice",
            format!("step {step} reads {lattice}; return before the terminal field to edit"),
        ),
        other => Refusal::new("field.recipe", other.to_string()),
    })
}

/// The coarse unproved display of any compiled plan that holds a terminal field.
/// The field adapter calls this when the certified display refuses that field.
pub fn preview_plan(
    plan: &Plan,
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<Preview, Refusal> {
    let controls = printing::Options {
        tolerance: options.tolerance.clone(),
        max_cells: options.max_cells,
        max_vertices: options.max_vertices,
    };
    let mesh = match printing::preview::mesh(plan, &controls, dec)? {
        Some(mesh) => mesh,
        None => printing::mesh_plan_by_signs(plan, &controls, dec)?,
    };
    Ok(Preview {
        mesh,
        proof: Proof::Unproved,
    })
}

/// Preview controls scaled to the plan: a visual target of one thirty-second of its
/// longest bounding-box side, with the default cell and vertex limits. The target is
/// not a guaranteed limit and is unrelated to any export accuracy.
pub fn default_preview_options(plan: &Plan, dec: &mut Decider) -> Result<PreviewOptions, Refusal> {
    let bounds = printing::bounds(plan, dec)?;
    let extent = (0..3)
        .map(|i| &bounds[i][1] - &bounds[i][0])
        .max()
        .expect("three axes");
    let defaults = PreviewOptions::default();
    let tolerance = &extent * &Rational::from_ratio(1, 32).unwrap();
    Ok(PreviewOptions {
        tolerance: if tolerance.sign() == Sign::Positive {
            tolerance
        } else {
            defaults.tolerance
        },
        ..defaults
    })
}

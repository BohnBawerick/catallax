//! Fixed-column IGES S/G/D/P/T records, with stable order and metadata.
use crate::{IgesError, Units, exact};
use catallax_numbers::Rational;
use catallax_topology::FaceStyle;
use std::collections::BTreeMap;

pub(crate) enum Value {
    Length(Rational),
    Text(String),
}
impl From<usize> for Value {
    fn from(x: usize) -> Self {
        Self::Text(x.to_string())
    }
}
pub(crate) struct Entity {
    pub kind: usize,
    pub form: usize,
    pub transform: usize,
    pub root: bool,
    pub values: Vec<Value>,
    /// Directory level number; zero for none.
    pub level: usize,
    /// Directory colour: a standard colour number, or the negated pointer to
    /// a colour definition (type 314); zero for none.
    pub colour: i64,
}
#[derive(Default)]
pub(crate) struct Graph {
    pub entities: Vec<Entity>,
    /// Colour definitions already written.
    colours: BTreeMap<[Rational; 3], usize>,
}
/// What the start and global sections say of a file.
pub(crate) struct Heading {
    pub start: &'static str,
    /// The least length the file tells apart, in its units.
    pub resolution: String,
}
impl Graph {
    pub fn add(&mut self, kind: usize, form: usize, values: Vec<Value>) -> usize {
        let id = self.entities.len() * 2 + 1;
        self.entities.push(Entity {
            kind,
            form,
            transform: 0,
            root: false,
            values,
            level: 0,
            colour: 0,
        });
        id
    }
    pub fn lengths(&self) -> impl Iterator<Item = Rational> + '_ {
        self.entities
            .iter()
            .flat_map(|e| &e.values)
            .filter_map(|v| match v {
                Value::Length(q) => Some(q.clone()),
                _ => None,
            })
    }
    /// Attaches a NAME property (type 406 form 15) to `entity` through the
    /// property pointers after its parameters, with no associativities.
    pub fn name(&mut self, entity: usize, name: Option<&String>) -> Result<(), IgesError> {
        let Some(name) = name else {
            return Ok(());
        };
        // A delimiter could split the name across parameter records.
        if !name.is_ascii() || name.contains([',', ';']) {
            return Err(IgesError::UnrepresentableDefinition(
                "an IGES name is ASCII without commas or semicolons and the body name is not",
            ));
        }
        let property = self.add(
            406,
            15,
            vec![text(1), text(format!("{}H{name}", name.len()))],
        );
        self.entities[(entity - 1) / 2]
            .values
            .extend([text(0), text(1), text(property)]);
        Ok(())
    }
    /// Writes a face's level and colour into its directory entry.
    pub fn style(&mut self, entity: usize, style: &FaceStyle) -> Result<(), IgesError> {
        let index = (entity - 1) / 2;
        if let Some(layer) = &style.layer {
            let level = layer.parse::<usize>().ok().filter(|l| *l > 0).ok_or(
                IgesError::UnrepresentableDefinition(
                    "an IGES level is a positive number and the layer name is not one",
                ),
            )?;
            self.entities[index].level = level;
        }
        if let Some(colour) = &style.colour {
            let value = match standard_colour(colour) {
                Some(number) => number,
                None => -i64::try_from(self.colour(colour)?).expect("directory pointer fits"),
            };
            self.entities[index].colour = value;
        }
        Ok(())
    }
    /// One colour definition (type 314) per distinct colour, in percent.
    fn colour(&mut self, colour: &[Rational; 3]) -> Result<usize, IgesError> {
        if let Some(id) = self.colours.get(colour) {
            return Ok(*id);
        }
        let hundred = Rational::from_i64(100);
        let mut values = Vec::with_capacity(3);
        for part in colour {
            if *part < Rational::zero() || *part > Rational::one() {
                return Err(IgesError::UnrepresentableDefinition(
                    "a colour component outside 0 to 1",
                ));
            }
            values.push(text(exact::decimal(&(part * &hundred))?));
        }
        let id = self.add(314, 0, values);
        self.colours.insert(colour.clone(), id);
        Ok(id)
    }
    /// The file, and the largest rounding of a length it was written with.
    pub fn file(
        &self,
        heading: &Heading,
        scale: &Rational,
        units: Units,
    ) -> Result<(String, Rational), IgesError> {
        let mut file = String::new();
        let mut rounding = Rational::zero();
        record(&mut file, heading.start, 'S', 1);
        let (flag, name) = match units {
            Units::Millimetres => (2, "2HMM"),
        };
        // IGES 5.3 global parameters 1..26. No host paths or wall-clock metadata.
        let global = format!(
            "1H,,1H;,8HCatallax,8Hgeometry,8HCatallax,8HCatallax,32,38,6,308,15,8HCatallax,1.0,{flag},{name},1,1.0,15H19700101.000000,{},1.0E99,0H,0H,11,0,15H19700101.000000,0H;",
            heading.resolution
        );
        let gcount = chunks(&global, 72)?.len();
        for (i, c) in chunks(&global, 72)?.into_iter().enumerate() {
            record(&mut file, &c, 'G', i + 1);
        }
        let mut pdata = Vec::new();
        let mut pline = 1;
        let unit = units.millimetres();
        for (i, e) in self.entities.iter().enumerate() {
            let id = 2 * i + 1;
            let mut fields = vec![e.kind.to_string()];
            for value in &e.values {
                fields.push(match value {
                    Value::Length(q) => {
                        let (text, error) = exact::written(&(&(q * scale) / &unit))?;
                        rounding = rounding.max(&error * &unit);
                        text
                    }
                    Value::Text(text) => text.clone(),
                });
            }
            let parameters = fields.join(",") + ";";
            let lines = chunks(&parameters, 64)?;
            // Status: visible, physically dependent except MSBO roots, geometry,
            // hierarchy top-down. Entity sequence values occupy columns 74..80.
            let status = if e.root { "00000000" } else { "00010000" };
            let d1 = format!(
                "{:>8}{:>8}{:>8}{:>8}{:>8}{:>8}{:>8}{:>8}{status}",
                e.kind, pline, 0, 0, e.level, 0, e.transform, 0
            );
            let d2 = format!(
                "{:>8}{:>8}{:>8}{:>8}{:>8}{:>8}{:>8}{:>8}{:>8}",
                e.kind,
                0,
                e.colour,
                lines.len(),
                e.form,
                "",
                "",
                "",
                0
            );
            record(&mut file, &d1, 'D', id);
            record(&mut file, &d2, 'D', id + 1);
            for line in lines {
                pdata.push(format!("{line:<64} {id:>7}P{pline:>7}\n"));
                pline += 1;
            }
        }
        for line in pdata {
            file.push_str(&line);
        }
        record(
            &mut file,
            &format!(
                "S{:>7}G{:>7}D{:>7}P{:>7}",
                1,
                gcount,
                2 * self.entities.len(),
                pline - 1
            ),
            'T',
            1,
        );
        readable(&file)?;
        Ok((file, rounding))
    }
}
/// Reads a finished file's parameters back and refuses a number that a reader
/// could cut short.
fn readable(file: &str) -> Result<(), IgesError> {
    let parameters: String = file
        .lines()
        .filter(|line| line.as_bytes().get(72) == Some(&b'P'))
        .map(|line| &line[..64])
        .collect();
    let long = |field: &str| {
        let mantissa = field.split('E').next().unwrap_or_default();
        let digits = mantissa
            .trim_start_matches(['-', '0', '.'])
            .bytes()
            .filter(u8::is_ascii_digit)
            .count();
        field.starts_with(|c: char| c == '-' || c == '.' || c.is_ascii_digit())
            && !is_text(field)
            && digits > exact::READABLE as usize
    };
    if parameters.split([',', ';']).map(str::trim).any(long) {
        return Err(IgesError::UnrepresentableDefinition(
            "a written number is longer than readers parse",
        ));
    }
    Ok(())
}
fn record(file: &mut String, body: &str, section: char, sequence: usize) {
    file.push_str(&format!("{body:<72}{section}{sequence:>7}\n"));
}
/// Splits record text after a delimiter, or inside a Hollerith string that
/// is longer than a record; IGES text may continue into the next record.
fn chunks(mut s: &str, width: usize) -> Result<Vec<String>, IgesError> {
    let mut out = Vec::new();
    let mut in_text = false;
    while s.len() > width {
        let split = match s[..width].rfind([',', ';']) {
            Some(at) => {
                in_text = false;
                at + 1
            }
            None if in_text || is_text(s) => {
                in_text = true;
                width
            }
            None => {
                return Err(IgesError::UnrepresentableDefinition(
                    "numeric field exceeds IGES record width",
                ));
            }
        };
        out.push(s[..split].to_owned());
        s = &s[split..];
    }
    if !s.is_empty() {
        out.push(s.to_owned());
    }
    Ok(out)
}
/// Whether `s` starts with a Hollerith string, such as `4HName`.
fn is_text(s: &str) -> bool {
    let digits = s.bytes().take_while(u8::is_ascii_digit).count();
    digits > 0 && s.as_bytes().get(digits) == Some(&b'H')
}
pub(crate) fn lengths(p: [Rational; 3]) -> Vec<Value> {
    p.into_iter().map(Value::Length).collect()
}
pub(crate) fn text(s: impl ToString) -> Value {
    Value::Text(s.to_string())
}

/// The IGES standard colour number of a colour, 1 (black) to 8 (white).
fn standard_colour(colour: &[Rational; 3]) -> Option<i64> {
    let bits = colour
        .iter()
        .map(|c| {
            if c.is_zero() {
                Some(0)
            } else if *c == Rational::one() {
                Some(1)
            } else {
                None
            }
        })
        .collect::<Option<Vec<u8>>>()?;
    Some(match bits.as_slice() {
        [0, 0, 0] => 1,
        [1, 0, 0] => 2,
        [0, 1, 0] => 3,
        [0, 0, 1] => 4,
        [1, 1, 0] => 5,
        [1, 0, 1] => 6,
        [0, 1, 1] => 7,
        _ => 8,
    })
}

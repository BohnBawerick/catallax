//! A writer of small hand-made IGES files for tests.

#![allow(dead_code)]

/// A hand-made IGES file, written as the exchange tests write theirs.
#[derive(Default)]
pub struct Fixture {
    entities: Vec<(u32, u32, usize, String)>,
}

impl Fixture {
    pub fn new() -> Self {
        Self {
            entities: Vec::new(),
        }
    }

    pub fn add(&mut self, kind: u32, form: u32, transform: usize, params: &str) -> usize {
        self.entities.push((kind, form, transform, params.into()));
        2 * self.entities.len() - 1
    }

    pub fn bytes(&self) -> Vec<u8> {
        let record = |out: &mut String, text: &str, section: char, n: usize| {
            out.push_str(&format!("{text:<72}{section}{n:>7}\n"));
        };
        let global = "1H,,1H;,4Htest,7Hfixture,4Htest,4Htest,32,38,6,308,15,4Htest,1.0,2,2HMM,1,1.0,15H19700101.000000,1.0E-9,1.0E3,0H,0H,11,0,15H19700101.000000;";
        let mut out = String::new();
        record(&mut out, "hand-made fixture", 'S', 1);
        let global: Vec<char> = global.chars().collect();
        let g = global.chunks(72).count();
        for (i, chunk) in global.chunks(72).enumerate() {
            record(&mut out, &chunk.iter().collect::<String>(), 'G', i + 1);
        }
        let mut directory = String::new();
        let mut parameters = String::new();
        let mut line = 1;
        for (i, (kind, form, transform, params)) in self.entities.iter().enumerate() {
            let sequence = 2 * i + 1;
            let text: Vec<char> = format!("{kind},{params};").chars().collect();
            let lines = text.chunks(64).count();
            directory.push_str(&format!(
                "{kind:>8}{line:>8}{:>8}{:>8}{:>8}{:>8}{transform:>8}{:>8}{:>8}D{sequence:>7}\n",
                0, 0, 0, 0, 0, "00000000"
            ));
            directory.push_str(&format!(
                "{kind:>8}{:>8}{:>8}{lines:>8}{form:>8}{:>8}{:>8}{:>8}{:>8}D{:>7}\n",
                0,
                0,
                "",
                "",
                "",
                0,
                sequence + 1
            ));
            for chunk in text.chunks(64) {
                let chunk: String = chunk.iter().collect();
                parameters.push_str(&format!("{chunk:<64} {sequence:>7}P{line:>7}\n"));
                line += 1;
            }
        }
        out.push_str(&directory);
        out.push_str(&parameters);
        let d = 2 * self.entities.len();
        record(
            &mut out,
            &format!("S{:>7}G{g:>7}D{d:>7}P{:>7}", 1, line - 1),
            'T',
            1,
        );
        out.into_bytes()
    }

    /// A trimmed surface on `support` bounded by `pieces` in order.
    pub fn face(&mut self, support: usize, pieces: &[usize]) -> usize {
        let items: Vec<String> = pieces.iter().map(usize::to_string).collect();
        let composite = self.add(102, 0, 0, &format!("{},{}", pieces.len(), items.join(",")));
        let boundary = self.add(142, 0, 0, &format!("0,{support},0,{composite},2"));
        self.add(144, 0, 0, &format!("{support},1,0,{boundary}"))
    }

    /// A trimmed surface on `support` bounded by an outer loop and holes, each
    /// a list of pieces in order.
    pub fn faces(&mut self, support: usize, loops: &[&[usize]]) -> usize {
        let mut boundaries = Vec::new();
        for pieces in loops {
            let items: Vec<String> = pieces.iter().map(usize::to_string).collect();
            let composite = self.add(102, 0, 0, &format!("{},{}", pieces.len(), items.join(",")));
            let boundary = self.add(142, 0, 0, &format!("0,{support},0,{composite},2"));
            boundaries.push(boundary.to_string());
        }
        self.add(
            144,
            0,
            0,
            &format!("{support},1,{},{}", loops.len() - 1, boundaries.join(",")),
        )
    }

    /// A whole bilinear patch through four corners, first parameter fastest.
    pub fn patch(&mut self, corners: [[i64; 3]; 4]) -> usize {
        let controls: Vec<String> = corners
            .iter()
            .flat_map(|p| p.map(|c| format!("{c}.")))
            .collect();
        self.add(
            128,
            0,
            0,
            &format!(
                "1,1,1,1,0,0,1,0,0,0.,0.,1.,1.,0.,0.,1.,1.,1.,1.,1.,1.,{},0.,1.,0.,1.",
                controls.join(",")
            ),
        )
    }
}

//! What is known of a body beside its shape: where it touches itself, what is
//! unsure of it and what it is called.

use crate::{BodyId, FaceId, Model};
use catallax_numbers::Rational;
use std::sync::Arc;

/// What is told of a body beside its shape.
#[derive(Clone, PartialEq, Eq, Debug, Default, catallax_numbers::Transfer)]
pub struct BodyFacts {
    /// Where the boundary touches itself without sharing an edge, one point for
    /// each contact of two faces.
    pub touches: Vec<[Rational; 3]>,
    /// Why it is not sure which side of a face is material, where it is not.
    pub unsure: Option<String>,
    /// The name of the solid, empty where nothing gives it one.
    pub solid_name: String,
    /// The name of its product, empty where nothing gives it one.
    pub product_name: String,
}

impl Model {
    /// Stores what is told of a body.
    pub fn set_body_facts(&mut self, body: BodyId, facts: BodyFacts) {
        self.not_journaled("what is told of a body");
        self.body(body);
        if facts == BodyFacts::default() {
            self.body_facts.remove(&body);
        } else {
            self.body_facts.insert(body, Arc::new(facts));
        }
    }

    /// What is told of a body, where anything is.
    pub fn body_facts(&self, body: BodyId) -> Option<&BodyFacts> {
        self.body(body);
        self.body_facts.get(&body).map(Arc::as_ref)
    }

    /// Stores how far healing moved a corner of a face, in millimetres. The face may
    /// be that far from the part's own.
    pub fn set_face_moved(&mut self, face: FaceId, moved: Rational) {
        self.not_journaled("how far a face was moved");
        self.face(face);
        self.face_moves.insert(face, Arc::new(moved));
    }

    /// How far healing moved a corner of a face, where it did.
    pub fn face_moved(&self, face: FaceId) -> Option<&Rational> {
        self.face(face);
        self.face_moves.get(&face).map(Arc::as_ref)
    }
}

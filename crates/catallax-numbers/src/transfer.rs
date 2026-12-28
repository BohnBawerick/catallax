//! Internal codecs for body handover. The application module owns the public API.
//!
//! Shared objects are numbered, written once, then restored in dependency order.
//! Expression depth therefore does not become decoder call-stack depth.
//!
//! Three rules keep a part with many like walls small. A definition whose
//! content is all it is ([`Codec::VALUE`]) is written once however many equal
//! copies the body holds. Counts, positions and references take as many bytes
//! as they need. And a type writes what defines it, not the tables that follow
//! from that. Bytes are paid for by the word ([`WORD`]): copying and hashing
//! eight bytes is one step of the machine, not eight steps of arithmetic.

#![allow(missing_docs)]

use crate::{Decider, Refusal};
use sha2::{Digest, Sha256};
use std::{
    any::{Any, TypeId, type_name},
    cell::RefCell,
    collections::{BTreeMap, BTreeSet, HashMap, HashSet},
    sync::{Arc, Mutex, OnceLock},
};

const MAGIC: &[u8; 8] = b"CXBODY\0\0";
// Version 2 added free wires, version 3 added entity tolerances,
// version 4 added shared-sphere ellipse proofs to the geometry store,
// version 5 added the parameter tubes of pair trace pieces, version 6 lets
// a patch name what its controls are written out from, and version 7 writes
// equal definitions once, short counts and references, and no table that
// follows from what is written beside it.
const VERSION: u32 = 7;
const OLDEST_VERSION: u32 = 1;
/// The first version with short integers, records in order without a number of
/// their own, and splines and fact books without the tables that follow.
pub const COMPACT_VERSION: u32 = 7;
/// Bytes copied, compared or hashed for one unit of work.
const WORD: usize = 8;
/// Bytes that may pass before they are paid for.
const UNPAID: usize = 64;

mod json;
pub use json::charge_json_number;

pub fn invalid(detail: &str) -> Refusal {
    Refusal::new("handover.invalid-data", detail)
}

pub trait Codec: Sized + 'static {
    /// Whether the bytes written are all this value is: it holds no state that
    /// changes after it is made other than answers that follow from it. Equal
    /// shared values of such a type are written once and read back as one.
    const VALUE: bool = false;
    fn write(&self, writer: &mut Writer) -> Result<(), Refusal>;
    fn read(reader: &mut Reader<'_>) -> Result<Self, Refusal>;
    fn register(_registry: &mut Registry) {}
}

/// Retained metadata already has a lossless JSON representation.
#[doc(hidden)]
#[macro_export]
macro_rules! transfer_json {
    ($($ty:ty),* $(,)?) => {$ (
        impl $crate::transfer::Codec for $ty {
            fn write(&self, writer: &mut $crate::transfer::Writer) -> Result<(), $crate::Refusal> {
                writer.json(self)
            }
            fn read(reader: &mut $crate::transfer::Reader<'_>) -> Result<Self, $crate::Refusal> {
                reader.json()
            }
        }
    )*};
}

/// Metadata that the body names again and again: equal values are written once.
#[doc(hidden)]
#[macro_export]
macro_rules! transfer_json_once {
    ($($ty:ty),* $(,)?) => {$ (
        impl $crate::transfer::Codec for $ty {
            fn write(&self, writer: &mut $crate::transfer::Writer) -> Result<(), $crate::Refusal> {
                writer.json_once(self)
            }
            fn read(reader: &mut $crate::transfer::Reader<'_>) -> Result<Self, $crate::Refusal> {
                if reader.version() < $crate::transfer::COMPACT_VERSION {
                    reader.json()
                } else {
                    reader.json_once()
                }
            }
            fn register(registry: &mut $crate::transfer::Registry) {
                registry.json_once::<Self>();
            }
        }
    )*};
}

/// The type of a record that [`Writer::json_once`] writes.
struct Once<T>(std::marker::PhantomData<T>);

type Factory = fn(&mut Reader<'_>) -> Result<Box<dyn Any>, Refusal>;
type Emit = Box<dyn FnOnce(&mut Writer) -> Result<(), Refusal>>;

/// A shared object that is still to be written.
struct Pending {
    tag: &'static str,
    value: bool,
    emit: Option<Emit>,
}

/// Written bytes without the references among them: where each one goes, and
/// the object it names.
#[derive(Default)]
struct Record {
    bytes: Vec<u8>,
    references: Vec<(usize, u32)>,
}

type HandleRanges = RefCell<HashMap<TypeId, (Option<usize>, Option<u32>)>>;

#[derive(Default)]
struct RationalCache {
    values: HashMap<Vec<u8>, crate::Rational>,
    bytes: usize,
    /// Bytes read since the last payment.
    unpaid: usize,
}

/// Counts `bytes` more and pays for every whole word once enough have passed.
fn pay(decider: &mut Decider, unpaid: &mut usize, bytes: usize) -> Result<(), Refusal> {
    *unpaid = unpaid.saturating_add(bytes);
    if *unpaid >= UNPAID {
        let words = *unpaid / WORD;
        *unpaid %= WORD;
        decider.charge_work(words as u64)?;
    }
    Ok(())
}

/// The units for moving `bytes` in one go.
fn words(bytes: usize) -> u64 {
    bytes.div_ceil(WORD) as u64
}

fn reserve_bytes(decider: &mut Decider, bytes: &mut Vec<u8>, extra: usize) -> Result<(), Refusal> {
    if extra > bytes.capacity().saturating_sub(bytes.len()) {
        decider.charge_work(words(bytes.len()))?;
        // Most records are short, so the first room taken holds one.
        bytes
            .try_reserve(extra.max(UNPAID))
            .map_err(|_| Refusal::new("handover.resource-limit", "transfer allocation failed"))?;
        decider.check_deadline()?;
    }
    Ok(())
}

fn reserve<T>(decider: &mut Decider, values: &mut Vec<T>, extra: usize) -> Result<(), Refusal> {
    if extra > values.capacity().saturating_sub(values.len()) {
        decider.charge_work(values.len() as u64)?;
        values
            .try_reserve(extra)
            .map_err(|_| Refusal::new("handover.resource-limit", "transfer allocation failed"))?;
        decider.check_deadline()?;
    }
    Ok(())
}

#[derive(Default)]
pub struct Registry {
    visited: HashSet<TypeId>,
    factories: HashMap<&'static str, Factory>,
}

impl Registry {
    pub fn add<T: Codec>(&mut self) {
        if self.visited.insert(TypeId::of::<T>()) {
            T::register(self);
        }
    }

    pub fn json_once<T: serde::de::DeserializeOwned + 'static>(&mut self) {
        self.factories
            .insert(type_name::<Once<T>>(), |r| Ok(Box::new(r.json::<T>()?)));
    }
}

pub struct Writer<'a> {
    decider: &'a mut Decider,
    bytes: Vec<u8>,
    /// References in `bytes`, which are filled in once every object has its place.
    references: Vec<(usize, u32)>,
    unpaid: usize,
    keys: HashMap<(TypeId, usize), u32>,
    pending: Vec<Pending>,
    owners: Vec<Box<dyn Any>>,
    /// For each type written once by value, the number each value got.
    once: HashMap<TypeId, Box<dyn Any>>,
}

impl<'a> Writer<'a> {
    pub fn new(decider: &'a mut Decider) -> Self {
        Self {
            decider,
            bytes: Vec::new(),
            references: Vec::new(),
            unpaid: 0,
            keys: HashMap::new(),
            pending: Vec::new(),
            owners: Vec::new(),
            once: HashMap::new(),
        }
    }

    fn record(&mut self) -> Record {
        Record {
            bytes: std::mem::take(&mut self.bytes),
            references: std::mem::take(&mut self.references),
        }
    }

    pub fn charge(&mut self, units: usize) -> Result<(), Refusal> {
        pay(self.decider, &mut self.unpaid, units.saturating_mul(WORD))
    }

    pub fn bytes_written(&self) -> usize {
        self.bytes.len()
    }

    #[cfg(test)]
    pub(super) fn written_bytes(&self) -> &[u8] {
        &self.bytes
    }

    fn shared<T: 'static>(
        &mut self,
        pointer: usize,
        value: bool,
        owner: Box<dyn Any>,
        emit: Emit,
    ) -> Result<(), Refusal> {
        self.charge(1)?;
        let key = (TypeId::of::<T>(), pointer);
        let id = match self.keys.get(&key) {
            Some(id) => *id,
            None => {
                if self.keys.len() == self.keys.capacity() {
                    self.charge(self.keys.len())?;
                    self.keys.try_reserve(1).map_err(|_| {
                        Refusal::new(
                            "handover.resource-limit",
                            "transfer index allocation failed",
                        )
                    })?;
                    self.decider.check_deadline()?;
                }
                // A mutable cache may replace its Arc while later records are written.
                reserve(self.decider, &mut self.owners, 1)?;
                self.owners.push(owner);
                let id = self.object(type_name::<T>(), value, emit)?;
                self.keys.insert(key, id);
                id
            }
        };
        self.refer(id)
    }

    /// Numbers an object that `emit` will write.
    fn object(&mut self, tag: &'static str, value: bool, emit: Emit) -> Result<u32, Refusal> {
        self.charge(4)?;
        let id =
            u32::try_from(self.pending.len()).map_err(|_| invalid("too many shared objects"))?;
        reserve(self.decider, &mut self.pending, 1)?;
        self.pending.push(Pending {
            tag,
            value,
            emit: Some(emit),
        });
        Ok(id)
    }

    fn refer(&mut self, id: u32) -> Result<(), Refusal> {
        reserve(self.decider, &mut self.references, 1)?;
        self.references.push((self.bytes.len(), id));
        Ok(())
    }

    /// Writes `value` as JSON the first time, and a reference to that each time.
    pub fn json_once<T>(&mut self, value: &T) -> Result<(), Refusal>
    where
        T: serde::Serialize + Clone + Eq + std::hash::Hash + 'static,
    {
        fn numbers<T: 'static>(once: &mut HashMap<TypeId, Box<dyn Any>>) -> &mut HashMap<T, u32> {
            once.entry(TypeId::of::<T>())
                .or_insert_with(|| Box::new(HashMap::<T, u32>::new()))
                .downcast_mut()
                .expect("each type has its own table")
        }
        self.charge(4)?;
        let id = match numbers::<T>(&mut self.once).get(value) {
            Some(id) => *id,
            None => {
                let own = value.clone();
                let emit: Emit = Box::new(move |w| w.json(&own));
                let id = self.object(type_name::<Once<T>>(), false, emit)?;
                let known = numbers::<T>(&mut self.once);
                if known.len() == known.capacity() {
                    let count = known.len();
                    self.charge(count)?;
                }
                numbers::<T>(&mut self.once).insert(value.clone(), id);
                id
            }
        };
        self.refer(id)
    }

    pub fn raw(&mut self, bytes: &[u8]) -> Result<(), Refusal> {
        pay(self.decider, &mut self.unpaid, bytes.len())?;
        reserve_bytes(self.decider, &mut self.bytes, bytes.len())?;
        self.bytes.extend_from_slice(bytes);
        Ok(())
    }
}

pub struct Reader<'a> {
    version: u32,
    data: &'a [u8],
    at: usize,
    objects: &'a [Option<Box<dyn Any>>],
    decider: &'a mut Decider,
    handles: &'a HandleRanges,
    rationals: &'a mut RationalCache,
}

impl<'a> Reader<'a> {
    pub fn version(&self) -> u32 {
        self.version
    }

    pub fn json<T: serde::de::DeserializeOwned>(&mut self) -> Result<T, Refusal> {
        serde_json::from_slice(self.bytes()?).map_err(|_| invalid("invalid retained metadata"))
    }

    pub fn json_once<T: Clone + 'static>(&mut self) -> Result<T, Refusal> {
        let id = u32::read(self)?;
        self.objects
            .get(id as usize)
            .and_then(Option::as_ref)
            .and_then(|value| value.downcast_ref::<T>())
            .cloned()
            .ok_or_else(|| invalid("unresolved or mistyped shared text"))
    }

    pub fn handle<T: 'static>(&self, index: u32) {
        let mut handles = self.handles.borrow_mut();
        let entry = handles.entry(TypeId::of::<T>()).or_default();
        entry.1 = Some(entry.1.map_or(index, |old| old.max(index)));
    }

    pub fn arena<T: 'static>(&self, length: usize) -> Result<(), Refusal> {
        let mut handles = self.handles.borrow_mut();
        let entry = handles.entry(TypeId::of::<T>()).or_default();
        if entry.0.replace(length).is_some() {
            return Err(invalid("multiple arenas of the same kind"));
        }
        Ok(())
    }
    #[inline]
    pub fn take(&mut self, count: usize) -> Result<&'a [u8], Refusal> {
        let end = self
            .at
            .checked_add(count)
            .ok_or_else(|| invalid("length overflow"))?;
        let bytes = self
            .data
            .get(self.at..end)
            .ok_or_else(|| invalid("truncated record"))?;
        pay(self.decider, &mut self.rationals.unpaid, count)?;
        self.at = end;
        Ok(bytes)
    }

    #[inline]
    fn short(&mut self) -> Result<u64, Refusal> {
        let mut value = 0_u64;
        for shift in (0..64).step_by(7) {
            let byte = self.take(1)?[0];
            let part = u64::from(byte & 0x7f);
            // One value has one encoding: nothing over 64 bits, no empty end.
            if part << shift >> shift != part || (byte == 0 && shift > 0) {
                return Err(invalid("invalid short integer"));
            }
            value |= part << shift;
            if byte < 0x80 {
                return Ok(value);
            }
        }
        Err(invalid("invalid short integer"))
    }

    #[inline]
    pub fn bytes(&mut self) -> Result<&'a [u8], Refusal> {
        let count = self.count()?;
        self.take(count)
    }

    #[inline]
    pub fn count(&mut self) -> Result<usize, Refusal> {
        let count = usize::read(self)?;
        if count > self.data.len().saturating_sub(self.at) {
            return Err(invalid("record length exceeds input"));
        }
        Ok(count)
    }

    fn finish(&self) -> Result<(), Refusal> {
        if self.at == self.data.len() {
            Ok(())
        } else {
            Err(invalid("trailing record bytes"))
        }
    }
}

/// The order that puts every object after those it refers to. Iterative
/// postorder preserves graph sharing without recursive traversal.
fn children_first(records: &[Record], decider: &mut Decider) -> Result<Vec<usize>, Refusal> {
    decider.charge_work(records.len() as u64)?;
    let mut order = Vec::new();
    let mut state = vec![0_u8; records.len()];
    let mut stack = Vec::new();
    for start in 0..records.len() {
        if state[start] == 2 {
            continue;
        }
        reserve(decider, &mut stack, 1)?;
        stack.push((start, false));
        while let Some((id, exit)) = stack.pop() {
            if exit {
                state[id] = 2;
                reserve(decider, &mut order, 1)?;
                order.push(id);
            } else if state[id] != 2 {
                if state[id] == 1 {
                    return Err(invalid("cyclic shared definitions"));
                }
                state[id] = 1;
                reserve(decider, &mut stack, 1)?;
                stack.push((id, true));
                decider.charge_work(1 + records[id].references.len() as u64)?;
                for &(_, child) in records[id].references.iter().rev() {
                    let child = child as usize;
                    if state[child] != 2 {
                        reserve(decider, &mut stack, 1)?;
                        stack.push((child, false));
                    }
                }
            }
        }
    }
    Ok(order)
}

/// The final bytes of `record`, each reference in its place as the number the
/// object it names got.
fn filled(
    record: &Record,
    numbers: &[u32],
    into: &mut Vec<u8>,
    decider: &mut Decider,
) -> Result<(), Refusal> {
    decider.charge_work(words(record.bytes.len()) + record.references.len() as u64)?;
    into.clear();
    let room = record.bytes.len() + 5 * record.references.len();
    into.try_reserve(room)
        .map_err(|_| Refusal::new("handover.resource-limit", "transfer allocation failed"))?;
    let mut from = 0;
    for &(at, id) in &record.references {
        into.extend_from_slice(&record.bytes[from..at]);
        let (short, length) = short(u64::from(numbers[id as usize]));
        into.extend_from_slice(&short[..length]);
        from = at;
    }
    into.extend_from_slice(&record.bytes[from..]);
    Ok(())
}

/// The number of an object written before with the same type and bytes.
fn written_before(
    places: &[(usize, std::ops::Range<usize>)],
    candidates: &[u32],
    kind: usize,
    record: &[u8],
    output: &[u8],
    decider: &mut Decider,
) -> Result<Option<u32>, Refusal> {
    for &number in candidates {
        let (known, place) = &places[number as usize];
        if *known == kind && place.len() == record.len() {
            decider.charge_work(words(record.len()))?;
            if output[place.clone()] == *record {
                return Ok(Some(number));
            }
        }
    }
    Ok(None)
}

pub fn encode<T: Codec>(body: &T, decider: &mut Decider) -> Result<Vec<u8>, Refusal> {
    use std::hash::Hasher;
    let (root, records, kinds) = {
        let mut writer = Writer::new(decider);
        body.write(&mut writer)?;
        let root = writer.record();
        let mut records = Vec::new();
        let mut kinds = Vec::new();
        while records.len() < writer.pending.len() {
            writer.charge(1)?;
            let pending = &mut writer.pending[records.len()];
            let kind = (pending.tag, pending.value);
            let emit = pending
                .emit
                .take()
                .ok_or_else(|| invalid("missing shared object"))?;
            emit(&mut writer)?;
            reserve(writer.decider, &mut records, 1)?;
            reserve(writer.decider, &mut kinds, 1)?;
            records.push(writer.record());
            kinds.push(kind);
        }
        (root, records, kinds)
    };
    let order = children_first(&records, decider)?;
    let mut head = Writer::new(decider);
    head.raw(MAGIC)?;
    head.raw(&VERSION.to_le_bytes())?;
    type_name::<T>().write(&mut head)?;
    head.charge(kinds.len())?;
    let tags: BTreeSet<_> = kinds.iter().map(|(tag, _)| *tag).collect();
    let tags: Vec<_> = tags.into_iter().collect();
    tags.len().write(&mut head)?;
    for tag in &tags {
        (*tag).write(&mut head)?;
    }
    let head = head.bytes;
    // How many records there are is known once equal ones are written once, so
    // they are written apart and follow their number.
    let mut written = Writer::new(decider);
    let mut numbers = vec![0_u32; records.len()];
    let mut places: Vec<(usize, std::ops::Range<usize>)> = Vec::new();
    let mut equal: HashMap<u64, Vec<u32>> = HashMap::new();
    let mut record = Vec::new();
    for id in order {
        filled(&records[id], &numbers, &mut record, written.decider)?;
        let (tag, value) = kinds[id];
        written.charge(1 + tags.len().max(1).ilog2() as usize)?;
        let kind = tags
            .binary_search(&tag)
            .map_err(|_| invalid("missing record type"))?;
        let mut key = None;
        if value {
            written.decider.charge_work(words(record.len()))?;
            let mut hasher = std::hash::DefaultHasher::new();
            hasher.write_usize(kind);
            hasher.write(&record);
            let hash = hasher.finish();
            let known = equal.get(&hash).map_or(&[][..], Vec::as_slice);
            if let Some(number) = written_before(
                &places,
                known,
                kind,
                &record,
                &written.bytes,
                written.decider,
            )? {
                numbers[id] = number;
                continue;
            }
            key = Some(hash);
        }
        let number = u32::try_from(places.len()).map_err(|_| invalid("too many shared objects"))?;
        numbers[id] = number;
        kind.write(&mut written)?;
        record.len().write(&mut written)?;
        let start = written.bytes.len();
        written.raw(&record)?;
        reserve(written.decider, &mut places, 1)?;
        places.push((kind, start..written.bytes.len()));
        if let Some(hash) = key {
            if equal.len() == equal.capacity() {
                written.charge(equal.len())?;
            }
            equal.entry(hash).or_default().push(number);
        }
    }
    let written = written.bytes;
    filled(&root, &numbers, &mut record, decider)?;
    let mut output = Writer {
        bytes: head,
        ..Writer::new(decider)
    };
    places.len().write(&mut output)?;
    output.raw(&written)?;
    record.len().write(&mut output)?;
    output.raw(&record)?;
    output.decider.charge_work(words(output.bytes.len()))?;
    let digest = Sha256::digest(&output.bytes);
    output.raw(&digest)?;
    output.decider.check_deadline()?;
    Ok(output.bytes)
}

pub fn decode<T: Codec>(bytes: &[u8], decider: &mut Decider) -> Result<T, Refusal> {
    decider.charge_work(words(bytes.len()))?;
    if bytes.get(..8) != Some(MAGIC.as_slice()) {
        return Err(invalid("body handover magic is missing"));
    }
    let version = u32::from_le_bytes(
        bytes
            .get(8..12)
            .ok_or_else(|| invalid("truncated version"))?
            .try_into()
            .map_err(|_| invalid("truncated version"))?,
    );
    if !(OLDEST_VERSION..=VERSION).contains(&version) {
        return Err(Refusal::new(
            "handover.version-mismatch",
            "unsupported body handover format version",
        ));
    }
    let end = bytes
        .len()
        .checked_sub(32)
        .filter(|end| *end >= 12)
        .ok_or_else(|| invalid("truncated digest"))?;
    if Sha256::digest(&bytes[..end]).as_slice() != &bytes[end..] {
        return Err(invalid("body handover checksum mismatch"));
    }
    let mut registry = Registry::default();
    registry.add::<T>();
    let mut objects = Vec::new();
    let handles = RefCell::new(HashMap::new());
    let mut rationals = RationalCache::default();
    let mut reader = Reader {
        version,
        data: &bytes[12..end],
        at: 0,
        objects: &objects,
        decider,
        handles: &handles,
        rationals: &mut rationals,
    };
    if String::read(&mut reader)? != type_name::<T>() {
        return Err(invalid("wrong body handover kind"));
    }
    let count = reader.count()?;
    let mut factories = Vec::new();
    for _ in 0..count {
        let tag = String::read(&mut reader)?;
        factories.push(
            *registry
                .factories
                .get(tag.as_str())
                .ok_or_else(|| invalid("unknown shared record type"))?,
        );
    }
    let count = reader.count()?;
    // A record has its type and its length before its payload; before version 7
    // it also had its number, and all three had a fixed width.
    let compact = version >= COMPACT_VERSION;
    let least = if compact { 2 } else { 20 };
    if count > reader.data.len().saturating_sub(reader.at) / least {
        return Err(invalid("shared object count exceeds input"));
    }
    let mut at = reader.at;
    decider.charge_work(count as u64)?;
    objects
        .try_reserve_exact(count)
        .map_err(|_| Refusal::new("handover.resource-limit", "shared object allocation failed"))?;
    decider.check_deadline()?;
    objects.resize_with(count, || None);
    for place in 0..count {
        let mut reader = Reader {
            version,
            data: &bytes[12..end],
            at,
            objects: &objects,
            decider,
            handles: &handles,
            rationals: &mut rationals,
        };
        let id = if compact {
            place
        } else {
            u32::read(&mut reader)? as usize
        };
        if id >= count || objects[id].is_some() {
            return Err(invalid("invalid shared object number"));
        }
        let kind = usize::read(&mut reader)?;
        let factory = factories
            .get(kind)
            .ok_or_else(|| invalid("invalid shared record type"))?;
        let length = reader.count()?;
        let start = reader.at;
        reader.take(length)?;
        at = reader.at;
        let mut record = Reader {
            version,
            data: &bytes[12 + start..12 + start + length],
            at: 0,
            objects: &objects,
            decider,
            handles: &handles,
            rationals: &mut rationals,
        };
        let value = factory(&mut record)?;
        record.finish()?;
        objects[id] = Some(value);
    }
    let mut reader = Reader {
        version,
        data: &bytes[12..end],
        at,
        objects: &objects,
        decider,
        handles: &handles,
        rationals: &mut rationals,
    };
    let length = reader.count()?;
    let start = reader.at;
    reader.take(length)?;
    reader.finish()?;
    let mut root = Reader {
        version,
        data: &bytes[12 + start..12 + start + length],
        at: 0,
        objects: &objects,
        decider,
        handles: &handles,
        rationals: &mut rationals,
    };
    let value = T::read(&mut root)?;
    root.finish()?;
    for (length, index) in handles.borrow().values() {
        if let Some(index) = index
            && length.is_none_or(|length| *index as usize >= length)
        {
            return Err(invalid("handle outside its arena"));
        }
    }
    Ok(value)
}

macro_rules! integer {
    ($($ty:ty),*) => {$ (
        impl Codec for $ty {
            fn write(&self, w: &mut Writer) -> Result<(), Refusal> { w.raw(&self.to_le_bytes())?; Ok(()) }
            #[inline]
            fn read(r: &mut Reader<'_>) -> Result<Self, Refusal> {
                let bytes = r.take(std::mem::size_of::<Self>())?;
                Ok(Self::from_le_bytes(bytes.try_into().map_err(|_| invalid("invalid scalar width"))?))
            }
        }
    )*};
}
integer!(i8, u8, u16, u64, i32, i64, i128, u128);

/// Seven bits to a byte, lowest first, the high bit set on all but the last.
fn short(mut value: u64) -> ([u8; 10], usize) {
    let mut bytes = [0; 10];
    let mut length = 0;
    while value >= 0x80 {
        bytes[length] = value as u8 | 0x80;
        value >>= 7;
        length += 1;
    }
    bytes[length] = value as u8;
    (bytes, length + 1)
}

// Counts, positions, references and variant numbers are small as a rule.
impl Codec for usize {
    #[inline]
    fn write(&self, w: &mut Writer) -> Result<(), Refusal> {
        let (bytes, length) = short(*self as u64);
        w.raw(&bytes[..length])
    }
    #[inline]
    fn read(r: &mut Reader<'_>) -> Result<Self, Refusal> {
        let value = if r.version < COMPACT_VERSION {
            u64::read(r)?
        } else {
            r.short()?
        };
        Self::try_from(value).map_err(|_| invalid("index exceeds platform width"))
    }
}
impl Codec for u32 {
    #[inline]
    fn write(&self, w: &mut Writer) -> Result<(), Refusal> {
        (*self as usize).write(w)
    }
    #[inline]
    fn read(r: &mut Reader<'_>) -> Result<Self, Refusal> {
        if r.version < COMPACT_VERSION {
            let bytes = r.take(4)?;
            return Ok(Self::from_le_bytes(
                bytes
                    .try_into()
                    .map_err(|_| invalid("invalid scalar width"))?,
            ));
        }
        Self::try_from(r.short()?).map_err(|_| invalid("index exceeds its width"))
    }
}
impl Codec for num_bigint::BigInt {
    fn write(&self, w: &mut Writer) -> Result<(), Refusal> {
        let length = self.bits().saturating_div(8).saturating_add(1);
        w.decider.charge_work(length.div_ceil(WORD as u64))?;
        let bytes = self.to_signed_bytes_le();
        bytes.len().write(w)?;
        w.raw(&bytes)
    }
    fn read(r: &mut Reader<'_>) -> Result<Self, Refusal> {
        Ok(Self::from_signed_bytes_le(r.bytes()?))
    }
}
impl Codec for crate::Rational {
    const VALUE: bool = true;
    fn write(&self, w: &mut Writer) -> Result<(), Refusal> {
        self.n.write(w)?;
        self.d.write(w)
    }
    fn read(r: &mut Reader<'_>) -> Result<Self, Refusal> {
        let start = r.at;
        let numerator = r.bytes()?;
        let denominator = r.bytes()?;
        let key = &r.data[start..r.at];
        r.decider.charge_work(words(key.len()))?;
        // Only identical encodings reuse a completed canonicality check.
        if let Some(value) = r.rationals.values.get(key) {
            return Ok(value.clone());
        }
        let n = crate::Integer(num_bigint::BigInt::from_signed_bytes_le(numerator));
        let d = crate::Integer(num_bigint::BigInt::from_signed_bytes_le(denominator));
        if d.sign() != crate::Sign::Positive {
            return Err(invalid("non-positive rational denominator"));
        }
        let value =
            Self::new(n.clone(), d.clone()).ok_or_else(|| invalid("zero rational denominator"))?;
        if value.n != n || value.d != d {
            return Err(invalid("noncanonical rational"));
        }
        let cache = &mut *r.rationals;
        if cache.values.len() == cache.values.capacity() {
            r.decider.charge_work(words(cache.bytes))?;
            cache.values.try_reserve(1).map_err(|_| {
                Refusal::new(
                    "handover.resource-limit",
                    "rational cache allocation failed",
                )
            })?;
            r.decider.check_deadline()?;
        }
        r.decider.charge_work(words(key.len()))?;
        cache.bytes += key.len();
        cache.values.insert(key.to_vec(), value.clone());
        Ok(value)
    }
}
impl Codec for f64 {
    fn write(&self, w: &mut Writer) -> Result<(), Refusal> {
        self.to_bits().write(w)
    }
    fn read(r: &mut Reader<'_>) -> Result<Self, Refusal> {
        Ok(Self::from_bits(u64::read(r)?))
    }
}
impl Codec for bool {
    fn write(&self, w: &mut Writer) -> Result<(), Refusal> {
        u8::from(*self).write(w)
    }
    fn read(r: &mut Reader<'_>) -> Result<Self, Refusal> {
        match u8::read(r)? {
            0 => Ok(false),
            1 => Ok(true),
            _ => Err(invalid("invalid boolean")),
        }
    }
}
impl Codec for String {
    fn write(&self, w: &mut Writer) -> Result<(), Refusal> {
        self.len().write(w)?;
        w.raw(self.as_bytes())?;
        Ok(())
    }
    fn read(r: &mut Reader<'_>) -> Result<Self, Refusal> {
        let n = r.count()?;
        String::from_utf8(r.take(n)?.to_vec()).map_err(|_| invalid("invalid UTF-8"))
    }
}

impl<T: Codec> Codec for Option<T> {
    fn write(&self, w: &mut Writer) -> Result<(), Refusal> {
        self.is_some().write(w)?;
        if let Some(x) = self {
            x.write(w)?;
        }
        Ok(())
    }
    fn read(r: &mut Reader<'_>) -> Result<Self, Refusal> {
        if bool::read(r)? {
            Ok(Some(T::read(r)?))
        } else {
            Ok(None)
        }
    }
    fn register(r: &mut Registry) {
        r.add::<T>();
    }
}
impl<T: Codec> Codec for Vec<T> {
    fn write(&self, w: &mut Writer) -> Result<(), Refusal> {
        w.charge(self.len())?;
        self.len().write(w)?;
        for x in self {
            x.write(w)?;
        }
        Ok(())
    }
    fn read(r: &mut Reader<'_>) -> Result<Self, Refusal> {
        let n = r.count()?;
        (0..n).map(|_| T::read(r)).collect()
    }
    fn register(r: &mut Registry) {
        r.add::<T>();
    }
}
impl<T: Codec, const N: usize> Codec for [T; N] {
    fn write(&self, w: &mut Writer) -> Result<(), Refusal> {
        w.charge(self.len())?;
        for x in self {
            x.write(w)?;
        }
        Ok(())
    }
    fn read(r: &mut Reader<'_>) -> Result<Self, Refusal> {
        let mut values = std::array::from_fn(|_| None);
        for value in &mut values {
            *value = Some(T::read(r)?);
        }
        Ok(values.map(Option::unwrap))
    }
    fn register(r: &mut Registry) {
        r.add::<T>();
    }
}
impl<T: Codec> Codec for Arc<T> {
    fn write(&self, w: &mut Writer) -> Result<(), Refusal> {
        w.charge(3)?;
        let value = self.clone();
        w.shared::<Self>(
            Arc::as_ptr(self) as usize,
            T::VALUE,
            Box::new(self.clone()),
            Box::new(move |w| value.as_ref().write(w)),
        )
    }
    fn read(r: &mut Reader<'_>) -> Result<Self, Refusal> {
        let id = u32::read(r)?;
        r.objects
            .get(id as usize)
            .and_then(Option::as_ref)
            .and_then(|x| x.downcast_ref::<Self>())
            .cloned()
            .ok_or_else(|| invalid("unresolved or mistyped shared reference"))
    }
    fn register(r: &mut Registry) {
        r.factories
            .insert(type_name::<Self>(), |r| Ok(Box::new(Arc::new(T::read(r)?))));
        r.add::<T>();
    }
}
impl<T: Codec> Codec for Arc<[T]> {
    fn write(&self, w: &mut Writer) -> Result<(), Refusal> {
        w.charge(3)?;
        let value = self.clone();
        w.shared::<Self>(
            Arc::as_ptr(self) as *const () as usize,
            T::VALUE,
            Box::new(self.clone()),
            Box::new(move |w| {
                w.charge(value.len())?;
                value.len().write(w)?;
                for x in value.iter() {
                    x.write(w)?;
                }
                Ok(())
            }),
        )
    }
    fn read(r: &mut Reader<'_>) -> Result<Self, Refusal> {
        let id = u32::read(r)?;
        r.objects
            .get(id as usize)
            .and_then(Option::as_ref)
            .and_then(|x| x.downcast_ref::<Self>())
            .cloned()
            .ok_or_else(|| invalid("unresolved slice reference"))
    }
    fn register(r: &mut Registry) {
        r.factories.insert(type_name::<Self>(), |r| {
            let value: Arc<[T]> = Vec::<T>::read(r)?.into();
            Ok(Box::new(value))
        });
        r.add::<T>();
    }
}
impl<T: Codec> Codec for Box<T> {
    fn write(&self, w: &mut Writer) -> Result<(), Refusal> {
        self.as_ref().write(w)
    }
    fn read(r: &mut Reader<'_>) -> Result<Self, Refusal> {
        Ok(Box::new(T::read(r)?))
    }
    fn register(r: &mut Registry) {
        r.add::<T>();
    }
}
impl<T: Codec> Codec for OnceLock<T> {
    fn write(&self, w: &mut Writer) -> Result<(), Refusal> {
        let value = self.get();
        value.is_some().write(w)?;
        if let Some(x) = value {
            x.write(w)?;
        }
        Ok(())
    }
    fn read(r: &mut Reader<'_>) -> Result<Self, Refusal> {
        Ok(Option::<T>::read(r)?.map_or_else(Self::new, Self::from))
    }
    fn register(r: &mut Registry) {
        r.add::<T>();
    }
}
impl<T: Codec> Codec for Mutex<T> {
    fn write(&self, w: &mut Writer) -> Result<(), Refusal> {
        self.lock()
            .map_err(|_| invalid("poisoned retained data"))?
            .write(w)
    }
    fn read(r: &mut Reader<'_>) -> Result<Self, Refusal> {
        Ok(Self::new(T::read(r)?))
    }
    fn register(r: &mut Registry) {
        r.add::<T>();
    }
}
impl<A: Codec, B: Codec> Codec for (A, B) {
    fn write(&self, w: &mut Writer) -> Result<(), Refusal> {
        self.0.write(w)?;
        self.1.write(w)
    }
    fn read(r: &mut Reader<'_>) -> Result<Self, Refusal> {
        Ok((A::read(r)?, B::read(r)?))
    }
    fn register(r: &mut Registry) {
        r.add::<A>();
        r.add::<B>();
    }
}
impl<A: Codec, B: Codec, C: Codec> Codec for (A, B, C) {
    fn write(&self, w: &mut Writer) -> Result<(), Refusal> {
        self.0.write(w)?;
        self.1.write(w)?;
        self.2.write(w)
    }
    fn read(r: &mut Reader<'_>) -> Result<Self, Refusal> {
        Ok((A::read(r)?, B::read(r)?, C::read(r)?))
    }
    fn register(r: &mut Registry) {
        r.add::<A>();
        r.add::<B>();
        r.add::<C>();
    }
}
impl<A: Codec, B: Codec, C: Codec, D: Codec> Codec for (A, B, C, D) {
    fn write(&self, w: &mut Writer) -> Result<(), Refusal> {
        self.0.write(w)?;
        self.1.write(w)?;
        self.2.write(w)?;
        self.3.write(w)
    }
    fn read(r: &mut Reader<'_>) -> Result<Self, Refusal> {
        Ok((A::read(r)?, B::read(r)?, C::read(r)?, D::read(r)?))
    }
    fn register(r: &mut Registry) {
        r.add::<A>();
        r.add::<B>();
        r.add::<C>();
        r.add::<D>();
    }
}

impl<K: Codec + Ord, V: Codec> Codec for BTreeMap<K, V> {
    fn write(&self, w: &mut Writer) -> Result<(), Refusal> {
        w.charge(self.len())?;
        self.len().write(w)?;
        for (k, v) in self {
            k.write(w)?;
            v.write(w)?;
        }
        Ok(())
    }
    fn read(r: &mut Reader<'_>) -> Result<Self, Refusal> {
        let n = r.count()?;
        let mut map = Self::new();
        for _ in 0..n {
            if map.insert(K::read(r)?, V::read(r)?).is_some() {
                return Err(invalid("duplicate map key"));
            }
        }
        Ok(map)
    }
    fn register(r: &mut Registry) {
        r.add::<K>();
        r.add::<V>();
    }
}
impl<T: Codec + Ord> Codec for BTreeSet<T> {
    fn write(&self, w: &mut Writer) -> Result<(), Refusal> {
        w.charge(self.len())?;
        self.len().write(w)?;
        for x in self {
            x.write(w)?;
        }
        Ok(())
    }
    fn read(r: &mut Reader<'_>) -> Result<Self, Refusal> {
        let n = r.count()?;
        let mut set = Self::new();
        for _ in 0..n {
            if !set.insert(T::read(r)?) {
                return Err(invalid("duplicate set entry"));
            }
        }
        Ok(set)
    }
    fn register(r: &mut Registry) {
        r.add::<T>();
    }
}
impl<T: Codec + Clone> Codec for im::Vector<T> {
    fn write(&self, w: &mut Writer) -> Result<(), Refusal> {
        w.charge(self.len())?;
        self.len().write(w)?;
        for x in self {
            x.write(w)?;
        }
        Ok(())
    }
    fn read(r: &mut Reader<'_>) -> Result<Self, Refusal> {
        Ok(Vec::<T>::read(r)?.into_iter().collect())
    }
    fn register(r: &mut Registry) {
        r.add::<T>();
    }
}
impl<K: Codec + Clone + Ord, V: Codec + Clone> Codec for im::OrdMap<K, V> {
    fn write(&self, w: &mut Writer) -> Result<(), Refusal> {
        w.charge(self.len())?;
        self.len().write(w)?;
        for (k, v) in self {
            k.write(w)?;
            v.write(w)?;
        }
        Ok(())
    }
    fn read(r: &mut Reader<'_>) -> Result<Self, Refusal> {
        Ok(BTreeMap::<K, V>::read(r)?.into_iter().collect())
    }
    fn register(r: &mut Registry) {
        r.add::<K>();
        r.add::<V>();
    }
}
impl<T: Codec + Clone + Ord> Codec for im::OrdSet<T> {
    fn write(&self, w: &mut Writer) -> Result<(), Refusal> {
        w.charge(self.len())?;
        self.len().write(w)?;
        for x in self {
            x.write(w)?;
        }
        Ok(())
    }
    fn read(r: &mut Reader<'_>) -> Result<Self, Refusal> {
        Ok(BTreeSet::<T>::read(r)?.into_iter().collect())
    }
    fn register(r: &mut Registry) {
        r.add::<T>();
    }
}

// Existing public mark/fact codes are static strings. Bound the interner so
// repeated imports reuse them and arbitrary input cannot leak unbounded memory.
impl Codec for &'static str {
    fn write(&self, w: &mut Writer) -> Result<(), Refusal> {
        self.len().write(w)?;
        w.raw(self.as_bytes())
    }
    fn read(r: &mut Reader<'_>) -> Result<Self, Refusal> {
        static STRINGS: OnceLock<Mutex<BTreeSet<&'static str>>> = OnceLock::new();
        let text = String::read(r)?;
        let mut strings = STRINGS
            .get_or_init(Default::default)
            .lock()
            .map_err(|_| invalid("code interner poisoned"))?;
        if let Some(text) = strings.get(text.as_str()) {
            return Ok(*text);
        }
        if text.len() + strings.iter().map(|s| s.len()).sum::<usize>() > 65_536 {
            return Err(invalid("retained code vocabulary exceeds limit"));
        }
        let text = Box::leak(text.into_boxed_str());
        strings.insert(text);
        Ok(text)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Rational, Real};

    /// The bytes a writer before version 7 made: every count in eight bytes,
    /// and each record with its number, the place of its type and its length.
    fn stored(version: u32, kind: &str, records: &[(u32, &str, &[u8])], root: &[u8]) -> Vec<u8> {
        fn counted(into: &mut Vec<u8>, bytes: &[u8]) {
            into.extend((bytes.len() as u64).to_le_bytes());
            into.extend(bytes);
        }
        let mut bytes = MAGIC.to_vec();
        bytes.extend(version.to_le_bytes());
        counted(&mut bytes, kind.as_bytes());
        let tags: BTreeSet<_> = records.iter().map(|(_, tag, _)| *tag).collect();
        let tags: Vec<_> = tags.into_iter().collect();
        bytes.extend((tags.len() as u64).to_le_bytes());
        for tag in &tags {
            counted(&mut bytes, tag.as_bytes());
        }
        bytes.extend((records.len() as u64).to_le_bytes());
        for (id, tag, record) in records {
            bytes.extend(id.to_le_bytes());
            bytes.extend((tags.binary_search(tag).unwrap() as u64).to_le_bytes());
            counted(&mut bytes, record);
        }
        counted(&mut bytes, root);
        signed(bytes)
    }

    /// `bytes` with their checksum.
    fn signed(mut bytes: Vec<u8>) -> Vec<u8> {
        let digest = Sha256::digest(&bytes);
        bytes.extend_from_slice(&digest);
        bytes
    }

    #[derive(crate::Transfer, Debug, PartialEq)]
    struct Versioned {
        kept: u64,
        #[transfer(since = 5)]
        added: u64,
        #[transfer(skip)]
        cached: u64,
    }

    #[test]
    fn a_field_since_a_version_reads_as_default_from_older_records() {
        let value = Versioned {
            kept: 11,
            added: 12,
            cached: 13,
        };
        let bytes = encode(&value, &mut Decider::default()).unwrap();
        assert_eq!(&bytes[8..12], &VERSION.to_le_bytes());
        // Written and read back now: the field since version 5 travels, the
        // skipped cache does not.
        assert_eq!(
            decode::<Versioned>(&bytes, &mut Decider::default()).unwrap(),
            Versioned {
                kept: 11,
                added: 12,
                cached: 0,
            }
        );
        // A version 4 record of the same type has no such field. The record
        // ends with the root's length and its bytes, `kept` alone.
        let old = stored(4, type_name::<Versioned>(), &[], &11_u64.to_le_bytes());
        assert_eq!(
            decode::<Versioned>(&old, &mut Decider::default()).unwrap(),
            Versioned {
                kept: 11,
                added: 0,
                cached: 0,
            }
        );
    }

    #[test]
    fn fixed_arrays_decode_empty_values_and_refuse_invalid_elements() {
        let bytes = encode(&[0_u64; 0], &mut Decider::default()).unwrap();
        assert_eq!(
            decode::<[u64; 0]>(&bytes, &mut Decider::default()).unwrap(),
            [0_u64; 0]
        );
        let mut bytes = encode(&[true, false, true], &mut Decider::default()).unwrap();
        let end = bytes.len() - 32;
        bytes[end - 1] = 7;
        let digest = Sha256::digest(&bytes[..end]);
        bytes[end..].copy_from_slice(&digest);
        assert_eq!(
            decode::<[bool; 3]>(&bytes, &mut Decider::default())
                .unwrap_err()
                .code,
            "handover.invalid-data"
        );
    }

    #[test]
    fn numbered_objects_refuse_duplicate_and_out_of_range_ids() {
        let kind = type_name::<Vec<Arc<u64>>>();
        let tag = type_name::<Arc<u64>>();
        let [one, two] = [1_u64.to_le_bytes(), 2_u64.to_le_bytes()];
        // Two references, each four bytes wide.
        let mut root = 2_u64.to_le_bytes().to_vec();
        root.extend([0, 0, 0, 0, 1, 0, 0, 0]);
        let read = |ids: [u32; 2]| {
            let records = [(ids[0], tag, &one[..]), (ids[1], tag, &two[..])];
            decode::<Vec<Arc<u64>>>(&stored(6, kind, &records, &root), &mut Decider::default())
        };
        assert_eq!(read([0, 1]).unwrap(), [Arc::new(1), Arc::new(2)]);
        for ids in [[2, 1], [0, 0]] {
            assert_eq!(read(ids).unwrap_err().code, "handover.invalid-data");
        }
        // Since version 7 a record's place is its number, and a reference to
        // one that has not been read yet is refused.
        let bytes = encode(&vec![Arc::new(1_u64)], &mut Decider::default()).unwrap();
        let end = bytes.len() - 32;
        assert_eq!(&bytes[end - 2..end], &[1, 0]);
        let mut corrupt = bytes[..end].to_vec();
        corrupt[end - 1] = 1;
        assert_eq!(
            decode::<Vec<Arc<u64>>>(&signed(corrupt), &mut Decider::default())
                .unwrap_err()
                .code,
            "handover.invalid-data"
        );
    }

    #[test]
    fn short_integers_have_one_encoding_each() {
        for value in [0, 1, 127, 128, 16_383, 16_384, u64::MAX >> 1, u64::MAX] {
            let bytes = encode(&(value as usize), &mut Decider::default()).unwrap();
            assert_eq!(
                decode::<usize>(&bytes, &mut Decider::default()).unwrap(),
                value as usize
            );
        }
        let bytes = encode(&5_usize, &mut Decider::default()).unwrap();
        let end = bytes.len() - 32;
        assert_eq!(&bytes[end - 2..end], &[1, 5]);
        // An empty last byte, and more than 64 bits.
        let mut wide = vec![0xff; 9];
        wide.push(2);
        for last in [vec![0x85, 0], wide] {
            let mut corrupt = bytes[..end - 2].to_vec();
            corrupt.push(last.len() as u8);
            corrupt.extend(last);
            assert_eq!(
                decode::<usize>(&signed(corrupt), &mut Decider::default())
                    .unwrap_err()
                    .code,
                "handover.invalid-data"
            );
        }
    }

    #[test]
    fn equal_definitions_are_written_once_and_read_back_as_one() {
        // A sum of the same two numbers, made again for each like wall.
        let wall = || {
            let [a, b] = [7, 9].map(|n| Real::from(Rational::from_ratio(n, 5).unwrap()));
            &a + &b
        };
        let one = encode(&vec![wall()], &mut Decider::default()).unwrap();
        let walls: Vec<_> = (0..100).map(|_| wall()).collect();
        assert!(!walls[0].same_node(&walls[99]));
        let bytes = encode(&walls, &mut Decider::default()).unwrap();
        // Each further wall is one reference.
        assert_eq!(bytes.len(), one.len() + 99);
        let read: Vec<Real> = decode(&bytes, &mut Decider::default()).unwrap();
        assert_eq!(read.len(), 100);
        assert!(read.iter().all(|value| value.same_node(&read[0])));
        assert_eq!(encode(&read, &mut Decider::default()).unwrap(), bytes);
        assert!(read[0].same_definition(&walls[0]));
        // A shared cell can change, so two that are equal now stay two.
        let cells: Vec<_> = (0..2).map(|_| Arc::new(Mutex::new(3_u64))).collect();
        let bytes = encode(&cells, &mut Decider::default()).unwrap();
        let read: Vec<Arc<Mutex<u64>>> = decode(&bytes, &mut Decider::default()).unwrap();
        assert!(!Arc::ptr_eq(&read[0], &read[1]));
    }

    /// Any type with a JSON form that has no codec of its own.
    type Name = std::path::PathBuf;
    crate::transfer_json_once!(Name);

    #[test]
    fn a_name_used_again_is_a_reference_to_its_text() {
        let name = |text: &str| Name::from(text.repeat(20));
        let once = encode(&vec![name("wall")], &mut Decider::default()).unwrap();
        let names = vec![name("wall"); 50];
        let bytes = encode(&names, &mut Decider::default()).unwrap();
        assert_eq!(bytes.len(), once.len() + 49);
        let read: Vec<Name> = decode(&bytes, &mut Decider::default()).unwrap();
        assert_eq!(read, names);
        let two = vec![name("wall"), name("cap"), name("wall")];
        let bytes = encode(&two, &mut Decider::default()).unwrap();
        assert_eq!(
            decode::<Vec<Name>>(&bytes, &mut Decider::default()).unwrap(),
            two
        );
        // Before version 7 the text itself stood in each place.
        let json = serde_json::to_vec(&two[1]).unwrap();
        let mut root = (json.len() as u64).to_le_bytes().to_vec();
        root.extend(json);
        let old = stored(6, type_name::<Name>(), &[], &root);
        assert_eq!(
            decode::<Name>(&old, &mut Decider::default()).unwrap(),
            two[1]
        );
    }

    #[test]
    fn repeated_rationals_keep_their_bytes_and_pay_for_every_read() {
        let rational = Rational::parse("123456789012345678901234567890123456789012345678901/700000000000000000000000000000000000000000000000003").unwrap();
        let source = vec![rational; 64];
        let bytes = encode(&source, &mut Decider::default()).unwrap();
        let (restored, work) = crate::with_operation_budget(1_000_000, || {
            decode::<Vec<Rational>>(&bytes, &mut Decider::default())
        });
        let restored = restored.unwrap();
        assert_eq!(restored, source);
        assert_eq!(encode(&restored, &mut Decider::default()).unwrap(), bytes);
        let (refused, spent) = crate::with_operation_budget(work.used - 1, || {
            decode::<Vec<Rational>>(&bytes, &mut Decider::default())
        });
        assert!(refused.is_err());
        assert!(spent.exhausted);
    }

    #[test]
    fn cached_rationals_do_not_admit_noncanonical_or_invalid_encodings() {
        let half = Rational::from_ratio(1, 2).unwrap();
        for (n, d) in [(2, 4), (0, 2), (1, 0), (-1, -2)] {
            let invalid = Rational {
                n: n.into(),
                d: d.into(),
            };
            let bytes = encode(
                &vec![half.clone(), half.clone(), invalid],
                &mut Decider::default(),
            )
            .unwrap();
            assert_eq!(
                decode::<Vec<Rational>>(&bytes, &mut Decider::default())
                    .unwrap_err()
                    .code,
                "handover.invalid-data"
            );
        }
    }

    #[test]
    fn shared_exact_definitions_keep_their_graph_and_integer_bits() {
        let rational = Rational::parse("123456789012345678901234567890123456789012345678901/700000000000000000000000000000000000000000000000003").unwrap();
        let real = Real::from(rational.clone()).sqrt();
        let bytes = encode(&(real.clone(), real), &mut Decider::default()).unwrap();
        let (first, second): (Real, Real) = decode(&bytes, &mut Decider::default()).unwrap();
        assert!(Arc::ptr_eq(&first.node, &second.node));
        let crate::real::Expr::Sqrt(inner) = &first.node.expr else {
            panic!("expression definition changed")
        };
        assert_eq!(inner.rational_ref().unwrap(), &rational);
        assert_eq!(
            encode(&(first, second), &mut Decider::default()).unwrap(),
            bytes
        );
    }

    #[test]
    fn deep_definitions_use_numbered_records() {
        let mut real = Real::from_i64(2).sqrt();
        for _ in 0..2000 {
            real = &real + &Real::one();
        }
        let bytes = encode(&real, &mut Decider::default()).unwrap();
        let imported: Real = decode(&bytes, &mut Decider::default()).unwrap();
        assert_eq!(encode(&imported, &mut Decider::default()).unwrap(), bytes);
    }

    #[test]
    fn checksummed_bad_lengths_and_tags_refuse_without_panicking() {
        for value in [vec![true], vec![false, true]] {
            let mut bytes = encode(&value, &mut Decider::default()).unwrap();
            let end = bytes.len() - 32;
            // The last root byte is a boolean. Keep the envelope checksum valid.
            bytes[end - 1] = 7;
            let digest = Sha256::digest(&bytes[..end]);
            bytes[end..].copy_from_slice(&digest);
            assert_eq!(
                decode::<Vec<bool>>(&bytes, &mut Decider::default())
                    .unwrap_err()
                    .code,
                "handover.invalid-data"
            );
        }
        let mut bytes = encode(&Vec::<u8>::new(), &mut Decider::default()).unwrap();
        let end = bytes.len() - 32;
        // The root is one byte, the count of the vector.
        assert_eq!(&bytes[end - 2..end], &[1, 0]);
        for count in [1, 0x7f] {
            bytes[end - 1] = count;
            let corrupt = signed(bytes[..end].to_vec());
            assert!(decode::<Vec<u8>>(&corrupt, &mut Decider::default()).is_err());
        }
    }

    #[test]
    fn concurrent_cache_fills_keep_the_tag_and_value_consistent() {
        for _ in 0..16 {
            let cells: Vec<_> = (0..4096)
                .map(|_| Arc::new(OnceLock::<u64>::new()))
                .collect();
            std::thread::scope(|scope| {
                scope.spawn(|| {
                    for (i, cell) in cells.iter().enumerate() {
                        cell.set(i as u64).unwrap();
                        std::thread::yield_now();
                    }
                });
                let bytes = encode(&cells, &mut Decider::default()).unwrap();
                let imported: Vec<Arc<OnceLock<u64>>> =
                    decode(&bytes, &mut Decider::default()).unwrap();
                for (i, cell) in imported.iter().enumerate() {
                    if let Some(value) = cell.get() {
                        assert_eq!(*value, i as u64);
                    }
                }
            });
        }
    }

    #[test]
    fn registered_objects_stay_alive_until_the_snapshot_finishes() {
        let value = Arc::new(42_u64);
        let weak = Arc::downgrade(&value);
        let mut decider = Decider::default();
        let mut writer = Writer::new(&mut decider);
        value.write(&mut writer).unwrap();
        drop(value);
        let emit = writer.pending[0].emit.take().unwrap();
        emit(&mut writer).unwrap();
        assert_eq!(weak.upgrade().as_deref(), Some(&42));
        drop(writer);
        assert!(weak.upgrade().is_none());
    }

    #[test]
    fn collection_walks_stop_before_visiting_a_large_payload() {
        use std::sync::atomic::{AtomicUsize, Ordering};
        static VISITED: AtomicUsize = AtomicUsize::new(0);
        struct Probe;
        impl Codec for Probe {
            fn write(&self, w: &mut Writer) -> Result<(), Refusal> {
                VISITED.fetch_add(1, Ordering::Relaxed);
                1_u8.write(w)
            }
            fn read(_: &mut Reader<'_>) -> Result<Self, Refusal> {
                unreachable!()
            }
        }
        let values: Vec<_> = (0..100_000).map(|_| Probe).collect();
        let (result, work) =
            crate::with_operation_budget(16, || encode(&values, &mut Decider::default()));
        assert!(result.is_err());
        assert!(work.exhausted);
        assert_eq!(VISITED.load(Ordering::Relaxed), 0);
    }

    #[test]
    fn json_walks_and_string_scans_refuse_before_materialization() {
        use std::sync::atomic::{AtomicUsize, Ordering};
        static VISITED: AtomicUsize = AtomicUsize::new(0);
        struct Probe;
        impl serde::Serialize for Probe {
            fn serialize<S: serde::Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
                VISITED.fetch_add(1, Ordering::Relaxed);
                serializer.serialize_u8(1)
            }
        }
        let values: Vec<_> = (0..100_000).map(|_| Probe).collect();
        let (result, work) = crate::with_operation_budget(16, || {
            let mut decider = Decider::default();
            let mut writer = Writer::new(&mut decider);
            writer.json(&values)
        });
        assert!(result.is_err());
        assert!(work.exhausted);
        assert_eq!(VISITED.load(Ordering::Relaxed), 0);
        let text = "unescaped-text".repeat(100_000);
        let ((result, written), work) = crate::with_operation_budget(16, || {
            let mut decider = Decider::default();
            let mut writer = Writer::new(&mut decider);
            (writer.json(&text), writer.bytes_written())
        });
        assert!(result.is_err());
        assert!(work.exhausted);
        assert_eq!(written, 0);
    }

    #[test]
    fn integer_conversion_is_charged_before_allocating_encoded_digits() {
        let value: num_bigint::BigInt = num_bigint::BigInt::from(1_u8) << 1_000_000_u32;
        let ((result, written), work) = crate::with_operation_budget(16, || {
            let mut decider = Decider::default();
            let mut writer = Writer::new(&mut decider);
            (value.write(&mut writer), writer.bytes_written())
        });
        assert!(result.is_err());
        assert!(work.exhausted);
        assert_eq!(written, 0);
    }

    #[test]
    fn metered_json_preserves_payload_and_reads_version_one() {
        struct Metadata(Vec<String>);
        impl Codec for Metadata {
            fn write(&self, w: &mut Writer) -> Result<(), Refusal> {
                w.json(&self.0)
            }
            fn read(r: &mut Reader<'_>) -> Result<Self, Refusal> {
                Ok(Self(serde_json::from_slice(&Vec::<u8>::read(r)?).unwrap()))
            }
        }
        let value = Metadata(vec!["line\nquote\"".into(), "é".into()]);
        let json = serde_json::to_vec(&value.0).unwrap();
        let kind = type_name::<Metadata>();
        let mut root = (json.len() as u64).to_le_bytes().to_vec();
        root.extend(&json);
        let bytes = encode(&value, &mut Decider::default()).unwrap();
        let end = bytes.len() - 32;
        assert_eq!(&bytes[end - json.len()..end], &json);
        let restored: Metadata = decode(&bytes, &mut Decider::default()).unwrap();
        assert_eq!(restored.0, value.0);
        // Every version before the short counts reads, and no unknown one.
        for version in OLDEST_VERSION..COMPACT_VERSION {
            let restored: Metadata =
                decode(&stored(version, kind, &[], &root), &mut Decider::default()).unwrap();
            assert_eq!(restored.0, value.0);
        }
        for version in [OLDEST_VERSION - 1, VERSION + 1] {
            assert_eq!(
                decode::<Metadata>(&stored(version, kind, &[], &root), &mut Decider::default())
                    .err()
                    .map(|refusal| refusal.code),
                Some("handover.version-mismatch")
            );
        }
    }
}

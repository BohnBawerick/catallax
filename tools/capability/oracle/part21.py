"""A small ISO 10303-21 reader written for the capability oracle.

It reads the DATA section into plain Python values and knows nothing about
Catallax. Strings stay str, numbers become float (the original text is kept
on the Number), enumerations become Enum, references become Ref, and typed
parameters such as LENGTH_MEASURE(1.E-7) become Typed.
"""
import re
from dataclasses import dataclass


@dataclass(frozen=True)
class Ref:
    id: int


@dataclass(frozen=True)
class Enum:
    name: str


@dataclass(frozen=True)
class Typed:
    name: str
    args: tuple


class Number(float):
    text = ''

    def __new__(cls, text):
        value = super().__new__(cls, float(text))
        value.text = text
        return value


@dataclass
class Entity:
    id: int
    name: str           # for a complex instance the first part's name
    args: list          # for a complex instance the args of the first part
    parts: dict         # every part name to its args (one entry for a simple instance)

    def part(self, name):
        return self.parts.get(name)


class Part21Error(ValueError):
    pass


TOKEN = re.compile(r"""
    (?P<ws>\s+)
  | (?P<string>'(?:[^']|'')*')
  | (?P<ref>\#\d+)
  | (?P<enum>\.[A-Z0-9_]+\.)
  | (?P<number>[+-]?(?:\d+\.?\d*(?:[Ee][+-]?\d+)?|\.\d+(?:[Ee][+-]?\d+)?))
  | (?P<keyword>!?[A-Z_][A-Z0-9_]*)
  | (?P<punct>[(),=;*$])
""", re.X)


def strip_comments(text):
    out, i = [], 0
    while i < len(text):
        if text[i] == "'":
            j = i + 1
            while j < len(text):
                if text[j] == "'":
                    if j + 1 < len(text) and text[j + 1] == "'":
                        j += 2
                        continue
                    break
                j += 1
            out.append(text[i:j + 1])
            i = j + 1
        elif text.startswith('/*', i):
            end = text.find('*/', i + 2)
            if end < 0:
                raise Part21Error('unterminated comment')
            i = end + 2
        else:
            out.append(text[i])
            i += 1
    return ''.join(out)


def tokens(text):
    position = 0
    while position < len(text):
        match = TOKEN.match(text, position)
        if not match:
            raise Part21Error(f'unexpected character {text[position]!r} at {position}')
        position = match.end()
        kind = match.lastgroup
        if kind != 'ws':
            yield kind, match.group()


class Parser:
    def __init__(self, items):
        self.items = list(items)
        self.at = 0

    def peek(self):
        return self.items[self.at] if self.at < len(self.items) else (None, None)

    def take(self, value=None):
        kind, text = self.peek()
        if kind is None or (value is not None and text != value):
            raise Part21Error(f'expected {value!r}, found {text!r}')
        self.at += 1
        return kind, text

    def value(self):
        kind, text = self.peek()
        if text == '(':
            return self.list()
        self.take()
        if kind == 'string':
            return text[1:-1].replace("''", "'")
        if kind == 'ref':
            return Ref(int(text[1:]))
        if kind == 'enum':
            return Enum(text[1:-1])
        if kind == 'number':
            return Number(text)
        if text == '$':
            return None
        if text == '*':
            return '*'
        if kind == 'keyword':
            return Typed(text, tuple(self.list()))
        raise Part21Error(f'unexpected token {text!r}')

    def list(self):
        self.take('(')
        values = []
        if self.peek()[1] == ')':
            self.take(')')
            return values
        while True:
            values.append(self.value())
            if self.peek()[1] == ',':
                self.take(',')
                continue
            self.take(')')
            return values


def value_text(value):
    if isinstance(value, Ref):
        return f'#{value.id}'
    if isinstance(value, Enum):
        return f'.{value.name}.'
    if isinstance(value, Typed):
        return f'{value.name}(' + ','.join(value_text(v) for v in value.args) + ')'
    if isinstance(value, Number):
        return value.text
    if isinstance(value, float):
        text = repr(value).upper()
        return text if '.' in text or 'E' in text else text + '.'
    if isinstance(value, int):
        return str(value)
    if isinstance(value, str):
        return '*' if value == '*' else "'" + value.replace("'", "''") + "'"
    if value is None:
        return '$'
    if isinstance(value, (list, tuple)):
        return '(' + ','.join(value_text(v) for v in value) + ')'
    raise Part21Error(f'cannot write {value!r}')


def entity_text(entity):
    if len(entity.parts) == 1:
        return f'#{entity.id}={entity.name}{value_text(entity.args)};'
    parts = ''.join(f'{name}{value_text(args)}' for name, args in entity.parts.items())
    return f'#{entity.id}=({parts});'


def write(header, entities, order=None):
    """A Part 21 file from a header text and an entity table."""
    ids = order or sorted(entities)
    body = '\n'.join(entity_text(entities[i]) for i in ids)
    return f'ISO-10303-21;\nHEADER;\n{header}\nENDSEC;\nDATA;\n{body}\nENDSEC;\nEND-ISO-10303-21;\n'


def header_of(text):
    start, end = text.find('HEADER;'), text.find('ENDSEC;')
    return text[start + len('HEADER;'):end].strip()


def parse(text):
    """Return {id: Entity} for the DATA section of a Part 21 file."""
    text = strip_comments(text)
    start = text.find('DATA;')
    end = text.rfind('ENDSEC;')
    if not text.lstrip().startswith('ISO-10303-21;') or start < 0 or end < start:
        raise Part21Error('not an ISO 10303-21 file with a DATA section')
    header = text[:start]
    schema = re.search(r"FILE_SCHEMA\s*\(\s*\(\s*'([^']*)'", header)
    parser = Parser(tokens(text[start + len('DATA;'):end]))
    entities = {}
    while parser.peek()[0] is not None:
        kind, ident = parser.take()
        if kind != 'ref':
            raise Part21Error(f'expected an instance name, found {ident!r}')
        number = int(ident[1:])
        parser.take('=')
        parts = {}
        order = []
        if parser.peek()[1] == '(':
            parser.take('(')
            while parser.peek()[1] != ')':
                _, name = parser.take()
                parts[name] = parser.list()
                order.append(name)
            parser.take(')')
        else:
            _, name = parser.take()
            parts[name] = parser.list()
            order.append(name)
        parser.take(';')
        if number in entities:
            raise Part21Error(f'#{number} is defined twice')
        entities[number] = Entity(number, order[0], parts[order[0]], parts)
    return {'schema': schema.group(1) if schema else None, 'entities': entities}

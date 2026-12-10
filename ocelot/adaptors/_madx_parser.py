"""Parse a single MAD-X sequence and construct Ocelot elements from its numeric data."""

import math
import operator
import re

import numpy as np

from ocelot.cpbd.elements import (
    Bend, Cavity, Drift, Marker, Matrix, Monitor, Quadrupole, Sextupole, UnknownElement,
)


NAME_PATTERN = r"[a-z_][a-z0-9_]*(?:\.[a-z0-9_]+)*"
_REFERENCE = re.compile(rf"{NAME_PATTERN}(?:\s*->\s*{NAME_PATTERN})?")
_NUMBER = re.compile(r"(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[ed][+-]?[0-9]+)?")
_TOKEN = re.compile(rf"{_NUMBER.pattern}|{_REFERENCE.pattern}|\*\*|\S")
_UNARY = {"+": operator.pos, "-": operator.neg}
_BINARY = {
    "+": (1, operator.add), "-": (1, operator.sub),
    "*": (2, operator.mul), "/": (2, operator.truediv),
    "^": (3, math.pow), "**": (3, math.pow),
}
_FUNCTIONS = {
    "abs": abs, "sqrt": math.sqrt, "exp": math.exp, "log": math.log,
    "log10": math.log10, "sin": math.sin, "cos": math.cos, "tan": math.tan,
    "asin": math.asin, "acos": math.acos, "atan": math.atan,
    "sinh": math.sinh, "cosh": math.cosh, "tanh": math.tanh,
}


def _finite(value):
    value = float(value)
    if not math.isfinite(value):
        raise ValueError("MAD-X expression produced a non-finite value")
    return value


def parse_expression(text):
    """Return a tree of numbers, reference names and permitted arithmetic operations."""
    tokens = [None, *reversed(_TOKEN.findall(text.lower()))]

    def parenthesized():
        operand = expression()
        if tokens[-1] != ")":
            raise ValueError("Expected ')' in MAD-X expression")
        tokens.pop()
        return operand

    def expression(min_precedence=1):
        token = tokens[-1]
        if token is None:
            raise ValueError("Expected an operand in MAD-X expression")
        tokens.pop()
        if token in _UNARY:
            left = (_UNARY[token], expression(3))
        elif token == "(":
            left = parenthesized()
        elif _NUMBER.fullmatch(token):
            left = _finite(token.replace("d", "e"))
        elif _REFERENCE.fullmatch(token):
            if tokens[-1] == "(":
                if token not in _FUNCTIONS:
                    raise ValueError(f"Unknown MAD-X function {token!r}")
                tokens.pop()
                left = (_FUNCTIONS[token], parenthesized())
            else:
                left = "".join(token.split())
        else:
            raise ValueError(f"Unexpected token {token!r} in MAD-X expression")

        while tokens[-1] in _BINARY:
            symbol = tokens[-1]
            precedence, operation = _BINARY[symbol]
            if precedence < min_precedence:
                break
            tokens.pop()
            # MAD-X groups operators of equal precedence from left to right, including powers.
            left = (operation, left, expression(precedence + 1))
        return left

    try:
        tree = expression()
    except RecursionError as exc:
        raise ValueError("MAD-X expression is nested too deeply") from exc
    if tokens[-1] is not None:
        raise ValueError(f"Unexpected token {tokens[-1]!r} in MAD-X expression")
    return tree


def evaluate(expression, lookup):
    """Evaluate a parsed expression using lookup(name) for numeric references."""
    def value(node):
        if isinstance(node, str):
            return _finite(lookup(node))
        if isinstance(node, float):
            return node
        operation, *operands = node
        return _finite(operation(*(value(operand) for operand in operands)))

    try:
        return value(expression)
    except KeyError as exc:
        raise ValueError(f"Unknown MAD-X reference {exc}") from exc
    except ArithmeticError as exc:
        raise ValueError(f"Invalid MAD-X arithmetic ({exc})") from exc
    except RecursionError as exc:
        raise ValueError("MAD-X expression is nested too deeply") from exc


_ELEMENTS = {
    "drift": (Drift, {"l"}),
    "marker": (Marker, set()),
    "monitor": (Monitor, {"l"}),
    "quadrupole": (Quadrupole, {"l", "k1", "tilt"}),
    "sextupole": (Sextupole, {"l", "k2", "tilt"}),
    "sbend": (Bend, {"l", "angle", "k1", "k2", "e1", "e2", "tilt", "hgap", "fint", "fintx", "h1", "h2"}),
    "matrix": (Matrix, {"l"}),
    "rfcavity": (Cavity, {"l", "volt", "lag", "freq", "harmon"}),
    "instrument": (UnknownElement, {"l"}),
    "rcollimator": (UnknownElement, {"l", "xsize", "ysize"}),
    "ecollimator": (UnknownElement, {"l", "xsize", "ysize"}),
    "hkicker": (UnknownElement, {"l", "kick", "tilt"}),
    "vkicker": (UnknownElement, {"l", "kick", "tilt"}),
}

_MATRIX_COEFFICIENT = re.compile(r"rm[1-6]{2}|kick[1-6]")


def validate_element(kind, parameters):
    """Reject unsupported types and keywords, including on unused definitions."""
    if kind not in _ELEMENTS:
        raise ValueError(f"Unsupported MAD-X element type {kind!r}")
    _, allowed = _ELEMENTS[kind]
    for key in parameters:
        if key in allowed or (kind == "matrix" and _MATRIX_COEFFICIENT.fullmatch(key)):
            continue
        raise ValueError(f"Unsupported parameter {key!r} for MAD-X {kind}")


def default_parameter(kind, key):
    """Return a MAD-X attribute's value when its declaration omits it."""
    if kind == "marker" and key == "l":
        return 0.0
    validate_element(kind, [key])
    if kind == "matrix" and key.startswith("rm") and key[2] == key[3]:
        return 1.0
    if kind == "sbend" and key == "fintx":
        return -1.0
    return 0.0


def make_element(kind, name, parameters):
    """Build an element from parsed MAD-X values without interpreting source text."""
    validate_element(kind, parameters)
    factory, _ = _ELEMENTS[kind]
    if factory is Cavity:
        freq = parameters.get("freq", 0.0)
        if parameters.get("harmon", 0.0) and freq <= 0.0:
            raise ValueError("An RFCAVITY with HARMON requires an explicit positive FREQ in MHz")
        # T_MADX = -tau_Ocelot. sin(2*pi*lag - k*T) = cos(phi - k*tau).
        return Cavity(l=parameters.get("l", 0.0), v=parameters.get("volt", 0.0) * 1e-3,
                      freq=freq * 1e6, phi=90.0 - 360.0 * parameters.get("lag", 0.0), eid=name)
    if factory is Matrix:
        # MAD-X starts with the identity map. Its fifth coordinate is -tau.
        matrix = Matrix(l=parameters.get("l", 0.0), eid=name)
        np.fill_diagonal(matrix.r, 1.0)
        for key, value in parameters.items():
            if key.startswith("rm"):
                i, j = int(key[2]) - 1, int(key[3]) - 1
                matrix.r[i, j] = -value if (i == 4) != (j == 4) else value
            elif key.startswith("kick"):
                i = int(key[4]) - 1
                matrix.b[i, 0] = -value if i == 4 else value
        return matrix
    if factory is UnknownElement:
        # Legacy placeholders retain their geometry and descriptive parameters.
        element = UnknownElement(eid=name)
        for key, value in parameters.items():
            setattr(element, key, value)
        return element
    if factory is Bend:
        parameters = dict(parameters)
        parameters["gap"] = 2.0 * parameters.pop("hgap", 0.0)
        parameters["h_pole1"] = parameters.pop("h1", 0.0)
        parameters["h_pole2"] = parameters.pop("h2", 0.0)
        if parameters.get("fintx", 0.0) < 0:
            del parameters["fintx"]  # MAD-X uses FINT for an unspecified exit integral.
    return factory(eid=name, **parameters)


_ASSIGNMENT = re.compile(rf"({NAME_PATTERN})\s*(:?=)\s*(.+)")
_DECLARATION = re.compile(rf"({NAME_PATTERN})\s*:\s*({NAME_PATTERN})")


def _statements(lines):
    """Yield semicolon-terminated statements with their first source line."""
    parts = []
    start = 1
    for line_number, line in enumerate(lines, 1):
        code = re.split(r"!|//|#", line, maxsplit=1)[0].lower()
        fragments = code.split(";")
        for index, fragment in enumerate(fragments):
            if fragment.strip():
                if not parts:
                    start = line_number
                parts.append(fragment.strip())
            if index < len(fragments) - 1 and parts:
                yield start, " ".join(parts)
                parts.clear()
    if parts:
        raise ValueError(f"line {start}: expected ';' at end of statement")


class _SequenceReader:
    def __init__(self):
        self.variables = {
            "pi": math.pi, "twopi": math.tau, "e": math.e,
            "degrad": 180 / math.pi, "raddeg": math.pi / 180,
        }
        self.elements = {}
        self.placements = []
        self.sequence_name = None
        self.closed = False
        self.refer = "centre"
        self.resolved = {}
        self.resolving = set()

    def lookup(self, name):
        if name in self.resolved:
            return self.resolved[name]
        if name in self.resolving:
            raise ValueError(f"Circular MAD-X reference {name!r}")
        if "->" in name:
            element, field = name.split("->")
            if element == self.sequence_name and field == "l":
                expression = self.length
            else:
                kind, parameters = self.elements[element]
                if field in parameters:
                    expression = parameters[field]
                else:
                    expression = default_parameter(kind, field)
        else:
            expression = self.variables[name]
        self.resolving.add(name)
        try:
            result = evaluate(expression, self.lookup)
        finally:
            self.resolving.remove(name)
        self.resolved[name] = result
        return result

    def numeric_value(self, operator, text):
        expression = parse_expression(text)
        if operator == ":=":
            return expression
        return evaluate(expression, self.lookup)

    def fields(self, parts):
        fields = {}
        for part in parts:
            assignment = _ASSIGNMENT.fullmatch(part.strip())
            if not assignment:
                raise ValueError(f"Expected a MAD-X parameter assignment, got {part!r}")
            name, operator, text = assignment.groups()
            if name in fields:
                raise ValueError(f"Duplicate parameter {name!r}")
            fields[name] = (operator, text)
        return fields

    def start_sequence(self, name, fields):
        if self.sequence_name is not None:
            raise ValueError("Expected a single MAD-X sequence")
        if "l" not in fields or fields.keys() - {"refer", "l"}:
            raise ValueError("A sequence requires 'l' and optionally 'refer'")
        if "refer" in fields:
            self.refer = fields["refer"][1].strip()
            if self.refer not in {"entry", "centre", "exit"}:
                raise ValueError(f"Unsupported sequence reference {self.refer!r}")
        self.length = self.numeric_value(*fields["l"])
        self.sequence_name = name

    def define_element(self, name, kind, fields):
        if kind in self.elements:
            kind, inherited = self.elements[kind]
        else:
            inherited = {}
        validate_element(kind, fields)
        params = inherited.copy()
        for key, assignment in fields.items():
            params[key] = self.numeric_value(*assignment)
        self.elements[name] = kind, params
        self.resolved.clear()

    def read_statement(self, statement, line_number):
        if statement == "endsequence":
            if self.sequence_name is None or self.closed:
                raise ValueError("Unexpected ENDSEQUENCE")
            self.closed = True
            return
        assignment = _ASSIGNMENT.fullmatch(statement)
        if assignment:
            name, operator, text = assignment.groups()
            self.variables[name] = self.numeric_value(operator, text)
            self.resolved.clear()
            return

        head, *parts = statement.split(",")
        head = head.strip()
        fields = self.fields(parts)
        declaration = _DECLARATION.fullmatch(head)
        if declaration and declaration[2] == "sequence":
            self.start_sequence(declaration[1], fields)
            return

        at = fields.pop("at", None)
        in_sequence = self.sequence_name is not None and not self.closed
        if in_sequence and at is None:
            raise ValueError("An element placement requires 'at'")
        if not in_sequence and at is not None:
            raise ValueError("Element placement outside a sequence")
        if declaration:
            name, kind = declaration.groups()
            self.define_element(name, kind, fields)
        elif in_sequence and head in self.elements and not fields:
            name = head
        else:
            raise ValueError(f"Unsupported MAD-X statement {statement!r}")
        if at is not None:
            self.placements.append((name, self.numeric_value(*at), line_number))

    def build(self):
        if not self.closed:
            raise ValueError("Expected a sequence terminated by ENDSEQUENCE")
        placed = {}
        records = []
        reference_offset = {"entry": 0.5, "centre": 0.0, "exit": -0.5}[self.refer]
        for name, position, line_number in self.placements:
            try:
                if name not in placed:
                    kind, params = self.elements[name]
                    values = {key: evaluate(value, self.lookup) for key, value in params.items()}
                    placed[name] = make_element(kind, name, values)
                element = placed[name]
                centre = evaluate(position, self.lookup) + reference_offset * element.l
                records.append((element, name, centre))
            except ValueError as exc:
                raise ValueError(f"line {line_number} ({name}): {exc}") from exc
        return records, evaluate(self.length, self.lookup)


def read_sequence(filename):
    reader = _SequenceReader()
    with open(filename) as lines:
        try:
            for line_number, statement in _statements(lines):
                if statement == "return" and reader.closed:
                    break
                try:
                    reader.read_statement(statement, line_number)
                except ValueError as exc:
                    raise ValueError(f"line {line_number}: {exc}") from exc
            return reader.build()
        except ValueError as exc:
            raise ValueError(f"{filename}: {exc}") from exc

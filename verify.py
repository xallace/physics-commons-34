"""Independent proof checker for eight equal masses, using only the Python standard library.
Use: python verify.py boxes.json
All acceptance decisions use integers or fractions. No floating point is used.
"""
import json
import sys
from fractions import Fraction
from math import isqrt
from pathlib import Path

GRID = 10**30
PRECONDITION_GRID = 10**12
FREE = [0, *range(2, 16)]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def ceil_div(numerator, denominator):
    return -( (-numerator) // denominator )


class Interval:
    """[lo/GRID, hi/GRID]. Arithmetic rounds outwards to the decimal grid."""
    __slots__ = ('lo', 'hi')

    def __init__(self, lo, hi):
        require(lo <= hi, 'empty interval')
        self.lo = lo
        self.hi = hi

    @classmethod
    def number(cls, value):
        if isinstance(value, Interval):
            return value
        value = Fraction(value)
        scaled = value.numerator * GRID
        return cls(scaled // value.denominator, ceil_div(scaled, value.denominator))

    def __add__(self, other):
        other = Interval.number(other)
        return Interval(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-Interval.number(other))

    def __rsub__(self, other):
        return Interval.number(other) + (-self)

    def __mul__(self, other):
        other = Interval.number(other)
        products = (self.lo * other.lo, self.lo * other.hi,
                    self.hi * other.lo, self.hi * other.hi)
        return Interval(min(products) // GRID, ceil_div(max(products), GRID))

    __rmul__ = __mul__

    def reciprocal(self):
        require(self.lo > 0 or self.hi < 0, 'division by an interval containing zero')
        return Interval(GRID**2 // self.hi, ceil_div(GRID**2, self.lo))

    def __truediv__(self, other):
        return self * Interval.number(other).reciprocal()

    def __rtruediv__(self, other):
        return Interval.number(other) * self.reciprocal()

    def square(self):
        squares = [self.lo**2, self.hi**2]
        lower = 0 if self.lo <= 0 <= self.hi else min(squares)
        return Interval(lower // GRID, ceil_div(max(squares), GRID))

    def sqrt(self):
        require(self.lo >= 0, 'square root of a negative lower bound')
        low = isqrt(self.lo * GRID)
        high = isqrt(self.hi * GRID)
        if high * high < self.hi * GRID:
            high += 1
        return Interval(low, high)

    def magnitude(self):
        return max(abs(self.lo), abs(self.hi))


ZERO = Interval.number(0)
ONE = Interval.number(1)


def exact(value):
    enclosure = Interval.number(value)
    require(enclosure.lo == enclosure.hi, 'parameter not exactly representable on working grid')
    return enclosure


def square_gap(radius, staggered):
    root_two = Interval.number(2).sqrt()
    coefficient = ONE / root_two + exact('0.25')
    target = coefficient * (ONE / radius.square() + ONE / (1 + radius))
    cosines = [ONE, ZERO, -ONE, ZERO]
    if staggered:
        cosine = ONE / root_two
        cosines = [cosine, -cosine, -cosine, cosine]
    interaction = ZERO
    for cosine in cosines:
        dist2 = 1 + radius.square() - 2 * radius * cosine
        interaction += cosine / (dist2 * dist2.sqrt())
    return interaction - target


def prove_ratios():
    brackets = [('aligned', False, '0.4445873560661721', '0.4445873560661722'),
                ('staggered', True, '0.5861626982918349', '0.5861626982918351')]
    for name, staggered, lower, upper in brackets:
        left = square_gap(exact(lower), staggered)
        right = square_gap(exact(upper), staggered)
        require(left.hi < 0 < right.lo, 'wrong radial-force signs for ' + name)
        print(f'{name}: {lower} < inner/outer radius < {upper}; opposite signs certified')
    corner = ONE / Interval.number(2).sqrt()
    require(square_gap(corner, True).lo > 0, 'unverified staggered corner sign')
    # The separate analytic proof uses this exact lower bound over the whole last interval.
    two = Interval.number(2)
    half_five = exact('2.5')
    minimum = two - two.sqrt()
    difference = ONE / (minimum * minimum.sqrt()) - ONE / (half_five * half_five.sqrt())
    require(difference.lo > exact('1.75').hi, 'unverified large-radius inequality')


def forces_and_jacobian(free_coords):
    require(len(free_coords) == 15, 'expected 15 unconstrained coordinates')
    flat = [free_coords[0], ZERO, *free_coords[1:]]
    force = flat[:]
    jac = [[ONE if row == col else ZERO for col in range(16)] for row in range(16)]
    min_distance = None
    for i in range(8):
        for j in range(i + 1, 8):
            idx = 2 * i
            jdx = 2 * j
            delta = [flat[idx + direction] - flat[jdx + direction] for direction in range(2)]
            dist2 = delta[0].square() + delta[1].square()
            require(dist2.lo > 0, 'collision not excluded')
            distance = dist2.sqrt()
            min_distance = distance.lo if min_distance is None else min(min_distance, distance.lo)
            inverse_cube = ONE / (dist2 * distance)
            inverse_fifth = inverse_cube / dist2
            for a in range(2):
                displacement = delta[a] * inverse_cube
                force[idx + a] -= displacement
                force[jdx + a] += displacement
                for b in range(2):
                    product = delta[a].square() if a == b else delta[a] * delta[b]
                    entry = (inverse_cube if a == b else ZERO) - 3 * product * inverse_fifth
                    jac[idx + a][idx + b] -= entry
                    jac[jdx + a][jdx + b] -= entry
                    jac[idx + a][jdx + b] += entry
                    jac[jdx + a][idx + b] += entry
    return [force[index] for index in FREE], [[jac[i][j] for j in FREE] for i in FREE], min_distance


def approximate_inverse(matrix):
    # Round a midpoint Jacobian to rational entries; invert that approximation exactly;
    # then round that inverse to an exact rational matrix C. It is only a preconditioner.
    n = len(matrix)
    augmented = []
    for i, row in enumerate(matrix):
        rational_row = []
        for entry in row:
            numerator = ((entry.lo + entry.hi) * PRECONDITION_GRID) // (2 * GRID)
            rational_row.append(Fraction(numerator, PRECONDITION_GRID))
        rational_row.extend(Fraction(int(i == j)) for j in range(n))
        augmented.append(rational_row)
    for k in range(n):
        pivot = max(range(k, n), key=lambda i: abs(augmented[i][k]))
        require(augmented[pivot][k] != 0, 'singular preconditioner')
        augmented[k], augmented[pivot] = augmented[pivot], augmented[k]
        pivot_value = augmented[k][k]
        augmented[k] = [entry / pivot_value for entry in augmented[k]]
        for i in range(n):
            if i != k:
                factor = augmented[i][k]
                augmented[i] = [x - factor * y for x, y in zip(augmented[i], augmented[k])]
    output = []
    for row in augmented:
        approximations = []
        for value in row[n:]:
            numerator = (value.numerator * PRECONDITION_GRID) // value.denominator
            approximations.append(exact(Fraction(numerator, PRECONDITION_GRID)))
        output.append(approximations)
    return output


def dot(row, col):
    return sum((x * y for x, y in zip(row, col)), ZERO)


def certify_box(center_strings, radius):
    center = [exact(entry) for entry in center_strings]
    box = [entry + Interval(-radius.lo, radius.hi) for entry in center]
    require(box[0].lo > 0, 'body zero must remain on the positive x-axis')
    center_force, center_jac, unused = forces_and_jacobian(center)
    _, box_jac, min_distance = forces_and_jacobian(box)
    inverse = approximate_inverse(center_jac)
    box_cols = list(zip(*box_jac))
    row_norms = []
    image_radii = []
    for i, row in enumerate(inverse):
        centered_step = dot(row, center_force)
        error_matrix_row = [(ONE if i == j else ZERO) - dot(row, col) for j, col in enumerate(box_cols)]
        row_norm = sum(entry.magnitude() for entry in error_matrix_row)
        row_norms.append(row_norm)
        enclosure_radius = centered_step.magnitude() + ceil_div(row_norm * radius.hi, GRID)
        image_radii.append(enclosure_radius)
    require(max(row_norms) < GRID, 'contraction not certified')
    require(max(image_radii) < radius.lo, 'Krawczyk image not strictly inside box')
    inertia = sum((entry.square() for entry in box), ZERO)
    return inertia, max(row_norms), max(image_radii), min_distance


def bound_text(value, places=12, upward=False):
    decimals = 10**places
    scaled = ceil_div(value * decimals, GRID) if upward else (value * decimals) // GRID
    whole, remainder = divmod(scaled, decimals)
    return f'{whole}.{remainder:0{places}d}'



def floor_cube_root(value):
    require(value >= 0, 'negative cube-root input')
    lo = 0
    hi = 1 << ((value.bit_length() + 2) // 3 + 1)
    while hi - lo > 1:
        middle = (lo + hi) // 2
        if middle**3 <= value:
            lo = middle
        else:
            hi = middle
    return lo


def cube_root_interval(value):
    require(value.lo > 0, 'nonpositive normalization scale')
    lo = floor_cube_root(value.lo * GRID**2)
    radicand = value.hi * GRID**2
    hi = floor_cube_root(radicand)
    return Interval(lo, hi if hi**3 == radicand else hi + 1)


def heptagon_cosine():
    # c=cos(2*pi/7) is the unique positive root of 8c^3+4c^2-4c-1.
    def polynomial(c):
        return 8 * c**3 + 4 * c**2 - 4 * c - 1
    lower = Fraction(3, 5)
    upper = Fraction(2, 3)
    require(polynomial(lower) < 0 < polynomial(upper), 'bad heptagon bracket')
    for step in range(85):
        mid = (lower + upper) / 2
        if polynomial(mid) < 0:
            lower = mid
        else:
            upper = mid
    return Interval(Interval.number(lower).lo, Interval.number(upper).hi)


def rotate(point, cosine, sine):
    x, y = point
    return (cosine * x - sine * y, sine * x + cosine * y)


def regular_orbit(count, cosine, sine):
    points = [(ONE, ZERO)]
    while len(points) < count:
        points.append(rotate(points[-1], cosine, sine))
    return points


def complete_symmetric_shapes():
    diagonal = ONE / Interval.number(2).sqrt()
    hept_cos = heptagon_cosine()
    hept_sin = (ONE - hept_cos.square()).sqrt()
    heptagon = regular_orbit(7, hept_cos, hept_sin) + [(ZERO, ZERO)]
    octagon = regular_orbit(8, diagonal, diagonal)
    square = regular_orbit(4, ZERO, ONE)
    shapes = {'heptagon and center': heptagon, 'regular octagon': octagon}
    for name, lower, upper, cos_twist, sin_twist in [
        ('aligned squares', '0.4445873560661721', '0.4445873560661722', ONE, ZERO),
        ('staggered squares', '0.5861626982918349', '0.5861626982918351', diagonal, diagonal),
    ]:
        radius = Interval(exact(lower).lo, exact(upper).hi)
        inner = []
        for outer in square:
            x, y = rotate(outer, cos_twist, sin_twist)
            inner.append((radius * x, radius * y))
        shapes[name] = square + inner
    normalized = {}
    for name, points in shapes.items():
        # Outer body at (1,0): its inward radial acceleration equals lambda here.
        eigenvalue = ZERO
        for x, y in points[1:]:
            dx = ONE - x
            dist2 = dx.square() + y.square()
            eigenvalue += dx / (dist2 * dist2.sqrt())
        scale = cube_root_interval(eigenvalue)
        normalized[name] = [(scale * x, scale * y) for x, y in points]
    return normalized


def verify_identifications(data, radius):
    shapes = complete_symmetric_shapes()
    coordinate_boxes = []
    for row in data['centers']:
        entries = [exact(value) + Interval(-radius.lo, radius.hi) for value in row]
        flat = [entries[0], ZERO, *entries[1:]]
        coordinate_boxes.append(list(zip(flat[::2], flat[1::2])))
    matches = {}
    for name, positions in shapes.items():
        matched_ids = []
        for index, candidate in enumerate(coordinate_boxes, start=1):
            assigned = set()
            for x, y in positions:
                options = [i for i, (bx, by) in enumerate(candidate)
                           if bx.lo <= x.lo <= x.hi <= bx.hi and by.lo <= y.lo <= y.hi <= by.hi]
                if len(options) != 1 or options[0] in assigned:
                    break
                assigned.add(options[0])
            if len(assigned) == 8:
                matched_ids.append(index)
        require(len(matched_ids) == 1, f'analytic shape not uniquely matched: {name}: {matched_ids}')
        matches[name] = matched_ids[0]
        print(f'Analytic shape lies in certified box {matched_ids[0]:02d}: {name}')
    return matches


def verify(data):
    prove_ratios()
    radius = exact(data['radius'])
    require(radius.lo > 0, 'box radius must be positive')
    rows = [certify_box(center, radius) for center in data['centers']]
    require(bool(rows), 'empty certificate list')
    intervals = sorted((row[0].lo, row[0].hi) for row in rows)
    gaps = [next_lo - hi for (_, hi), (next_lo, _) in zip(intervals, intervals[1:])]
    require(all(gap > 0 for gap in gaps), 'coinciding scale-normalized inertias not excluded')
    print('ID    lower I        upper I        contraction <=  image radius <=    separation >=')
    for index, (inertia, contract, image_radius, min_distance) in enumerate(rows, start=1):
        print(f'{index:02d}  {bound_text(inertia.lo, 8)}   {bound_text(inertia.hi, 8, True)}    '
              f'{bound_text(contract, 10, True)}     {bound_text(image_radius, 17, True)}    '
              f'{bound_text(min_distance, 8)}')
    print('Count of independently certified, pairwise inequivalent configurations:', len(rows))
    if gaps:
        print('Smallest gap between inertia intervals >=', bound_text(min(gaps), 12))
    print('Largest contraction bound <=', bound_text(max(row[1] for row in rows), 12, True))
    print('Largest Krawczyk image radius <=', bound_text(max(row[2] for row in rows), 17, True))
    verify_identifications(data, radius)
    collinear = [i for i, row in enumerate(data['centers'], 1)
                 if all(exact(value).lo == 0 for value in row[2::2])]
    require(len(collinear) == 1, 'expected one certified box invariant under coordinatewise y-reflection')
    print(f'Box {collinear[0]:02d}: reflection and local uniqueness certify collinearity.')
    print('Global completeness: NOT established. Official Commons checker: NOT run.')
    return rows


if __name__ == '__main__':
    path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name('boxes.json')
    verify(json.loads(path.read_text(encoding='utf-8')))

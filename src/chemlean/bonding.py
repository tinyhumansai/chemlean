"""Drawing molecules: joining atoms with bonds, and checking that each can form them.

`C(H * 3) - C(H * 2) - O - H` draws ethanol. A call hangs atoms or groups from an atom, and `-`
joins the last atom of one piece to the first atom of the next.
"""

from collections.abc import Iterable, Mapping
from dataclasses import dataclass, field, replace
from enum import Enum
from typing import Any

from chemlean.elements import Element
from chemlean.errors import ChemError
from chemlean.graphs import Atom, Ends, Graph, match, meaningless_mark


class Turn(Enum):
    """Which way the neighbours of an atom turn, in the order written, seen from the first."""

    CLOCKWISE = 1
    ANTICLOCKWISE = -1


clockwise, anticlockwise = Turn.CLOCKWISE, Turn.ANTICLOCKWISE


@dataclass(frozen=True)
class Order:
    """A bond that is not single, as in `C(H * 2) - double - C(H * 2)`."""

    name: str
    pairs: int
    same_side: bool | None = None

    @property
    def cis(self) -> "Order":
        """A double bond with the atoms written before and after it on the same side."""
        return self._sided(True)

    @property
    def trans(self) -> "Order":
        """A double bond with the atoms written before and after it on opposite sides."""
        return self._sided(False)

    def _sided(self, same: bool) -> "Order":
        if self.pairs != 2:
            raise ChemError(f"only a double bond has sides, not a {self.name} one")
        return replace(self, same_side=same)

    def __sub__(self, other: object) -> "Fragment":
        if not isinstance(other, Fragment):
            return NotImplemented
        if other.lead is not None:
            raise ChemError("two bonds follow each other with no atom between them")
        return replace(other, lead=self)


single, double, triple = Order("single", 1), Order("double", 2), Order("triple", 3)


@dataclass(frozen=True, eq=False)
class Link:
    """A bond that closes a ring. Hang it from two atoms, and it joins them."""

    order: Order


def bond(order: Order = single) -> Link:
    """Make a bond to close a ring with: hang it from both atoms that it joins.

    With `a = bond()`, the chain `C(H * 2, a) - C(H * 2) - C(H * 2, a)` is cyclopropane.
    """
    if not isinstance(order, Order):
        raise ChemError(f"cannot use {order!r} as a bond; write bond(), or bond(double)")
    if order.same_side is not None:
        raise ChemError("a bond that closes a ring cannot say which side its neighbours are on")
    return Link(order)


Slot = int | Link


@dataclass(frozen=True, eq=False)
class Fragment:
    """Part of a molecule: atoms joined by bonds. `molecule` or `ion` makes it a substance."""

    atoms: tuple[Atom, ...]
    slots: tuple[tuple[Slot, ...], ...]
    """What each atom is joined to, in the order written. A `Link` still needs its other end."""
    turns: tuple[int, ...]
    orders: Mapping[Ends, int] = field(default_factory=dict)
    sides: Mapping[Ends, tuple[int, int, bool]] = field(default_factory=dict)
    """The ends of each double bond that has sides, as written, and whether it is cis."""
    tail: int = 0
    """The atom that the next one joins. The first atom joins what came before."""
    lead: Order | None = None
    trail: Order | None = None
    closed: frozenset[Link] = frozenset()

    def __sub__(self, other: object) -> "Fragment":
        if isinstance(other, Order):
            if self.trail is not None:
                raise ChemError("two bonds follow each other with no atom between them")
            return replace(self, trail=other)
        if not isinstance(other, Fragment):
            return NotImplemented
        return self.join(other, len(self.atoms) + other.tail)

    def join(self, other: "Fragment", tail: int) -> "Fragment":
        """Join the last atom of this to the first of `other`."""
        if self.trail is not None and other.lead is not None:
            raise ChemError("two bonds follow each other with no atom between them")
        order = self.trail or other.lead or single
        shift, at = len(self.atoms), self.tail
        moved = [
            tuple(s + shift if isinstance(s, int) else s for s in slots) for slots in other.slots
        ]
        moved[0] = (at, *moved[0])
        slots = [*self.slots, *moved]
        slots[at] = (*slots[at], shift)
        orders = {**self.orders, **{_shifted(e, shift): n for e, n in other.orders.items()}}
        orders[frozenset((at, shift))] = order.pairs
        sides = {
            **self.sides,
            **{
                _shifted(e, shift): (x + shift, y + shift, s)
                for e, (x, y, s) in other.sides.items()
            },
        }
        if order.same_side is not None:
            sides[frozenset((at, shift))] = (at, shift, order.same_side)
        joined = Fragment(
            self.atoms + other.atoms,
            tuple(slots),
            self.turns + other.turns,
            orders,
            sides,
            tail,
            self.lead,
            other.trail,
            self.closed | other.closed,
        )
        return joined.close_links()

    def hang(self, branch: "Fragment | Link") -> "Fragment":
        """Hang a group, or one end of a link, from the last atom."""
        if isinstance(branch, Fragment):
            if branch.trail is not None:
                raise ChemError(f"the {branch.trail.name} bond after {branch} leads nowhere")
            return self.join(branch, self.tail)
        slots = list(self.slots)
        slots[self.tail] = (*slots[self.tail], branch)
        return replace(self, slots=tuple(slots)).close_links()

    def close_links(self) -> "Fragment":
        """Join each two atoms that the same link hangs from."""
        ends: dict[Link, list[int]] = {}
        for i, slots in enumerate(self.slots):
            for slot in slots:
                if isinstance(slot, Link):
                    ends.setdefault(slot, []).append(i)
        if any(link in self.closed or len(found) > 2 for link, found in ends.items()):
            raise ChemError("a bond joins two atoms, but this one hangs from more")
        result = self
        for link, found in ends.items():
            if len(found) == 2:
                result = result._close(link, *found)
        return result

    def _close(self, link: Link, i: int, j: int) -> "Fragment":
        if i == j or frozenset((i, j)) in self.orders:
            raise ChemError(f"cannot join {self.atoms[i].element} to itself, or to an atom twice")
        slots = list(self.slots)
        for here, there in ((i, j), (j, i)):
            slots[here] = tuple(there if slot is link else slot for slot in slots[here])
        orders = {**self.orders, frozenset((i, j)): link.order.pairs}
        return replace(self, slots=tuple(slots), orders=orders, closed=self.closed | {link})

    def graph(self) -> Graph:
        """The finished molecule, if nothing is left loose and every atom can form its bonds."""
        loose = self.lead or self.trail
        if loose is not None:
            raise ChemError(f"the {loose.name} bond at the end of {self} leads nowhere")
        neighbours = []
        for slots in self.slots:
            if any(isinstance(slot, Link) for slot in slots):
                raise ChemError(f"a bond in {self} hangs from only one atom; hang it from two")
            neighbours.append(tuple(slot for slot in slots if isinstance(slot, int)))
        for i, joined in enumerate(neighbours):
            _check_bonds(self.atoms[i], [self.orders[frozenset((i, j))] for j in joined], str(self))
            if self.turns[i] and len(joined) != 4:
                raise ChemError(
                    f"only an atom with four neighbours has a hand, "
                    f"but this {self.atoms[i].element} has {len(joined)}"
                )
        sides = {}
        for ends, (left, right, same) in self.sides.items():
            before = [j for j in neighbours[left] if j != right]
            after = [j for j in neighbours[right] if j != left]
            if not (1 <= len(before) <= 2 and 1 <= len(after) <= 2):
                raise ChemError("a double bond has sides only if both its atoms have neighbours")
            sides[ends] = before[0], after[-1], same
        graph = Graph(self.atoms, tuple(neighbours), self.orders, self.turns, sides)
        found = meaningless_mark(graph)
        if found is not None:
            raise ChemError(
                f"the hand or side stated at {self.atoms[found].element} in {self} means nothing: "
                "the other way round is the same molecule"
            )
        return graph

    def _unfinished(self, *_: object) -> Any:
        raise ChemError(
            f"{self} is a group of atoms, not a substance yet; join atoms to it with `-`, or wrap "
            "it in molecule(...) or ion(...) before it reacts"
        )

    __add__ = __radd__ = __mul__ = __rmul__ = __rshift__ = __rrshift__ = _unfinished

    def __eq__(self, other: object) -> bool:
        """Whether two finished drawings show the same molecule."""
        if not isinstance(other, Fragment):
            return NotImplemented
        return match(self.graph(), other.graph()) is not None

    __hash__ = None  # type: ignore[assignment]

    def __str__(self) -> str:
        counts = Graph(self.atoms, (), {}, (), {}).elements
        return "".join(f"{e}{n if n > 1 else ''}" for e, n in counts.items())


def _shifted(ends: Ends, shift: int) -> Ends:
    return frozenset(i + shift for i in ends)


def centre(
    element: Element,
    branches: Iterable[Fragment | Link],
    charge: int = 0,
    unpaired: int = 0,
    turn: Turn | None = None,
) -> Fragment:
    """One atom with groups hanging from it."""
    if turn is not None and not isinstance(turn, Turn):
        raise ChemError(f"turn must be clockwise or anticlockwise, not {turn!r}")
    if unpaired < 0:
        raise ChemError("the number of unpaired electrons cannot be negative")
    result = Fragment((Atom(element, charge, unpaired),), ((),), (turn.value if turn else 0,))
    for branch in branches:
        result = result.hang(branch)
    return result


def ring(chain: Fragment, order: Order = single) -> Fragment:
    """Join the last atom of a chain to its first."""
    if not isinstance(chain, Fragment):
        raise ChemError("ring closes a chain of atoms, such as ring(C(H * 2) - C(H * 2) - O)")
    link = bond(order)
    slots = list(chain.slots)
    slots[0] = (link, *slots[0])
    slots[chain.tail] = (*slots[chain.tail], link)
    return replace(chain, slots=tuple(slots)).close_links()


def _outer_electrons(element: Element) -> int | None:
    """How many electrons an atom can bond with, or `None` for metals with inner ones too."""
    # Each row ends in a noble gas. The long rows have 10 or 24 metals before their last six.
    for before, last in ((0, 2), (2, 10), (10, 18), (18, 36), (36, 54), (54, 86), (86, 118)):
        place = element.number - before
        if element.number <= last:
            inner = last - before - 8
            if last == 2 or place <= 2 or inner <= 0:
                return place
            return place - inner if place > inner + 2 else None
    raise AssertionError(element)


def _check_bonds(atom: Atom, orders: list[int], where: str) -> None:
    """Raise `ChemError` unless an atom has the electrons for its bonds, and enough of them.

    Atoms fill up to eight electrons around them, and H and He to two. Those with three or
    fewer, such as boron, use all they have. From the third row on, atoms can hold more.
    """
    total = _outer_electrons(atom.element)
    if total is None or not orders:
        return
    own, bonds = total - atom.charge, sum(orders)
    around, light = own + bonds, atom.element.number <= 10
    if own <= 3:
        fits = bonds + atom.unpaired == own
    elif around <= 8:
        fits = around + atom.unpaired == 8
    else:
        left = own - bonds - atom.unpaired
        fits = not light and left >= 0 and left % 2 == 0
    if not fits:
        charge = f" with charge {atom.charge:+}" if atom.charge else ""
        raise ChemError(
            f"{atom.element}{charge} cannot have {bonds} bonds and {atom.unpaired} unpaired "
            f"electrons in {where}; add the atoms, charge=, or unpaired= that are missing"
        )

# Licensed under a 3-clause BSD style license - see LICENSE.rst
"""
Named bit flags for integer masks.

A subclass of :class:`BitMask` declares what each bit of an integer mask
means.  The class interprets raw integer arrays, and an instance holds one:

.. code-block:: python

    class ImageBitMask(BitMask):
        prefix = "MASK"
        bits = [
            BitDef("NODATA", 0, "Pixel has no data"),
            BitDef("SATURATED", 1, "Pixel is saturated"),
            BitDef("COSMICRAY", 4, "Pixel is affected by a cosmic ray"),
        ]

    ImageBitMask.flagged(raw, flag="SATURATED")  # the class, on a raw array
    ImageBitMask.SATURATED  # a BitSelector for one bit

    mask = ImageBitMask(raw)  # an instance wraps an integer array
    mask.SATURATED[3, 1]  # a BitPlane: tests one pixel
    mask.SATURATED[region] = True  # sets the bit in a region

.. note::

    Adapted from ``mangadap/util/bitmask.py`` in the `MaNGA Data Analysis
    Pipeline <https://github.com/sdss/mangadap>`__ (BSD 3-Clause; see
    ``licenses/MANGADAP_LICENSE.rst``), the original implementation of
    :class:`BitMask`, by way of ``pypeit/core/bitmask.py`` in `PypeIt
    <https://github.com/pypeit/PypeIt>`__ and ``dc3/core/bitmask.py`` in
    ``dc3``.  The instance holding an array, and the exceptions, are adapted
    from ``pypeit/images/bitmaskarray.py`` and ``pypeit/pkg/exceptions.py`` in
    PypeIt (BSD 3-Clause; see ``licenses/PYPEIT_LICENSE.rst``), by way of
    ``dc3/core/bitmask.py`` and ``dc3/pkg/exceptions.py``.

    Two things differ from those sources.  **Bits are declared in the class
    body**, as a list of :class:`BitDef` objects, rather than passed to the
    constructor as parallel lists of keys and descriptions that must be kept
    in register.  And one class both interprets raw arrays and, as an
    instance, holds one, with no file-format machinery; serializing it is the
    job of whatever datamodel uses it.

    The earlier functions and classes of this module
    (:func:`bitfield_to_boolean_mask`, :func:`interpret_bit_flags`,
    :class:`BitFlagNameMap`, :func:`extend_bit_flag_map` and
    :class:`InvalidBitFlag`) are deprecated, and kept at the end of it.

Declaring a mask
----------------

``bits`` is declared as a list of :class:`BitDef` objects, each giving the bit's
name, position and description, as in the example above.  Positions are
always explicit, so each line of the declaration is the datamodel for one bit,
and the order of the list doesn't matter.  A position no bit declares is
reserved, as positions 2 and 3 are above.  When the class is created, the list
becomes the read-only mapping ``ImageBitMask.bits``, of name to :class:`BitDef`.
A subclass extends a mask with ``bits = [*Base.bits.values(), BitDef(...)]``.

A bit name must be a Python identifier of at most 68 characters that does
not begin with an underscore, and must not be the name of an attribute of
:class:`BitMask`, since each bit becomes an attribute of the class.  The
definition is fixed when the class is declared: ``bits``, ``prefix`` and the
bit attributes cannot be reassigned afterward (see :class:`BitMaskMeta`).

Selecting bits
--------------

Bits are always referred to by name, never by value.  Which elements to test
is given to :func:`~BitMask.flagged` and :func:`~BitMask.consolidate` as a
selection string, a logical expression over bit names (see
:func:`BitMask.parse` for the syntax):

.. code-block:: python

    mask.flagged(flag="SATURATED | COSMICRAY")  # either bit
    mask.flagged(flag="* - NODATA")  # any bit except NODATA
    mask.flagged(flag="SATURATED &! COSMICRAY")  # SATURATED, but no cosmic ray
    mask.flagged(flag="SATURATED & COSMICRAY")  # both bits
    mask.flagged(flag="(* - NODATA) &! COSMICRAY")  # any but NODATA, no cosmic ray

The same selections can be built in code as a :class:`BitSelector`, from the
bit attributes and methods of the class, such as
``ImageBitMask.SATURATED | ImageBitMask.COSMICRAY``.

The methods that change or unpack bits (:func:`~BitMask.turn_on`,
:func:`~BitMask.turn_off`, :func:`~BitMask.toggle`, :func:`~BitMask.unpack`
and the bit :func:`~BitMask.consolidate` sets) take the bits as a name or a
list of names, such as ``["SATURATED", "COSMICRAY"]``, and refuse a selection
string, which says which elements to test rather than which bits to change.

Masks as data
-------------

An instance holds an integer array, ``mask.array``.  The bit operators work on
its bits: ``a | b``, ``a & b``, ``a ^ b`` and ``~a`` give a mask of the same
class, and refuse a mask of another class, a boolean array or raw integers.
Every other :mod:`numpy` function treats a mask as its integer array.  A mask
has no default conversion to an array, so ``data[mask]`` raises: say which
array is meant, ``mask.array`` or ``mask.flagged()``.

Retiring a bit
--------------

A bit that is no longer set must still keep its position, or every later bit
changes value.  Retire one with ``retired=True``:

.. code-block:: python

    bits = [
        BitDef("NODATA", 0, "Pixel has no data"),
        BitDef("SATURATED", 1, "Pixel is saturated", retired=True),
        BitDef("LOWSNR", 2, "Pixel has low signal-to-noise"),
    ]

The description is kept deliberately: a mask written before the bit was
retired still has it set, and reading that file means knowing what the bit
*meant*.  So when reading, a retired bit counts like any other:
:func:`BitMask.flagged` with no ``flag`` tests it, and it can be named in any
selection.  When writing, it cannot be set, so it never reaches a new file;
it can still be cleared.  :func:`BitMask.keys` lists the bits that can be
set, and :func:`BitMask.all_keys` every declared bit.  A retired bit still
occupies its position and is still recorded in a header, so files written
under the older definition continue to validate.

Undeclared bits
---------------

A mask given an array with bits set that its class does not declare (a
reserved position, or a bit beyond the last) issues a :class:`BitMaskWarning`
saying how many elements are affected and which bits.  After that, those bits
are ignored: :func:`BitMask.flagged` tests only declared bits.
:func:`BitMask.undeclared` gives the same check as a boolean array.

FITS headers
------------

The header methods (:func:`BitMask.to_header`, :func:`BitMask.parse_header`,
:func:`BitMask.validate_header`) work with an
:class:`astropy.io.fits.Header`.

:func:`BitMask.to_header` writes one card per bit, plus a fingerprint:

.. code-block:: text

    PIXBIT00= 'NODATA  '           / Pixel has no data
    PIXBIT01= 'SATURATED'          / Pixel is saturated
    PIXBITH = 'c82f0b2f7589c237'   / Fingerprint of the bit definitions

The bit number is always two digits, so a keyword never changes as bits are
added, and the ``prefix`` is at most 6 characters, so that every keyword fits
the standard 8.  The fingerprint is a hash of the bit names and descriptions
(see :func:`BitMask.fingerprint`), which lets :func:`BitMask.validate_header`
notice a description that changed while its name stayed the same.

Bit flag name maps
------------------

:func:`BitMask.from_flag_name_map` makes a mask class from a
:class:`BitFlagNameMap`, the name map of :mod:`astropy.nddata.bitmask`, and
:func:`BitMask.to_flag_name_map` makes a map from a mask class.  The
deprecated functions of :mod:`astropy.nddata.bitmask` are at the end of this
module; each one's deprecation message names its replacement.
"""

import functools
import hashlib
import inspect
import json
import numbers
import operator
import re
import textwrap
import types
import warnings
from collections.abc import Mapping
from keyword import iskeyword
from typing import ClassVar

import numpy as np
from numpy.lib.mixins import NDArrayOperatorsMixin

from astropy.io import fits
from astropy.table import Table
from astropy.utils.decorators import deprecated
from astropy.utils.exceptions import AstropyDeprecationWarning

__all__ = [
    "BitDef",
    "BitFlagNameMap",
    "BitMask",
    "BitMaskCodingError",
    "BitMaskError",
    "BitMaskMeta",
    "BitMaskWarning",
    "BitPlane",
    "BitSelector",
    "InvalidBitFlag",
    "bitfield_to_boolean_mask",
    "extend_bit_flag_map",
    "interpret_bit_flags",
    "mask_or",
]

# The examples of the deprecated interface issue deprecation warnings; its
# tests are at the end of tests/test_bitmask.py.
__doctest_skip__ = [
    "BitFlagNameMap",
    "bitfield_to_boolean_mask",
    "extend_bit_flag_map",
    "interpret_bit_flags",
]


class BitMaskError(Exception):
    """
    Raised for invalid bitmask definitions or flag operations.

    This is also the base class of every exception the package raises.
    """


class BitMaskCodingError(BitMaskError):
    """
    Raised for a fault in how a mask class is written, not in how it is used.

    This marks a condition that no input value can produce, such as a
    :class:`~astropy.nddata.BitMask` that declares too many bits or an invalid bit
    name.  A user seeing it has found a definition to fix, not a call to
    correct.
    """


class BitMaskWarning(UserWarning):
    """
    Issued when stored bit definitions may not mean what the class says.

    For example, :func:`~astropy.nddata.BitMask.validate_header` issues it when a
    header's bit names and positions match the class but its fingerprint does
    not, which means a description changed while its name stayed the same.
    Turn it into an error with :func:`warnings.simplefilter` if that should
    never pass.
    """


class BitDef:
    """
    The declaration of one bit of a :class:`BitMask`.

    A mask class declares its bits as a list of these, in its ``bits``
    attribute.

    Parameters
    ----------
    name : str
        The bit name.  The :class:`BitMask` subclass checks it: it must be a
        Python identifier of at most 68 characters, not beginning with an
        underscore, and not the name of a :class:`BitMask` attribute.
    position : int
        The bit's position, from 0 to 63.  A position no bit of a class
        declares is reserved.
    description : str
        What the bit means.
    retired : bool, optional
        Whether the bit is retired: it keeps its position and is counted when
        reading, but can no longer be set.

    Raises
    ------
    BitMaskCodingError
        Raised if an argument is of the wrong type, or ``position`` is out of
        range.
    """

    __slots__ = ("_description", "_name", "_position", "_retired")

    def __init__(self, name, position, description, retired=False):
        if not isinstance(name, str):
            raise BitMaskCodingError(
                f"A bit name must be a string, not {type(name).__name__}."
            )
        if isinstance(position, bool) or not isinstance(position, int):
            raise BitMaskCodingError(
                f"The position of {name!r} must be an integer, not "
                f"{type(position).__name__}."
            )
        if not 0 <= position <= 63:
            raise BitMaskCodingError(
                f"The position of {name!r} must be from 0 to 63, since a mask must fit "
                f"in a 64-bit integer; got {position}."
            )
        if not isinstance(description, str):
            raise BitMaskCodingError(
                f"The description of {name!r} must be a string, not "
                f"{type(description).__name__}."
            )
        if not isinstance(retired, bool):
            raise BitMaskCodingError(
                f"retired must be True or False, not {type(retired).__name__}."
            )
        self._name = name
        self._position = position
        self._description = description
        self._retired = retired

    @property
    def name(self):
        """
        The bit name.
        """
        return self._name

    @property
    def position(self):
        """
        The bit's position.
        """
        return self._position

    @property
    def description(self):
        """
        What the bit means.
        """
        return self._description

    @property
    def retired(self):
        """
        Whether the bit is retired.
        """
        return self._retired

    def _key(self):
        """
        Return the values that identify the bit, for comparison and hashing.

        Returns
        -------
        tuple
            The name, position, description and retirement.
        """
        return (self._name, self._position, self._description, self._retired)

    def __eq__(self, other):
        if not isinstance(other, BitDef):
            return NotImplemented
        return self._key() == other._key()

    def __hash__(self):
        return hash(self._key())

    def __reduce__(self):
        return (BitDef, self._key())

    def __repr__(self):
        retired = ", retired=True" if self._retired else ""
        return (
            f"BitDef({self._name!r}, {self._position}, {self._description!r}{retired})"
        )


def _prefix_problem(prefix):
    """
    Describe what, if anything, makes a header keyword prefix invalid.

    A FITS keyword is at most 8 characters, drawn from upper-case letters,
    digits, hyphen and underscore.  The bit keywords append a two-digit bit
    number to the prefix, and the fingerprint keyword appends ``H``, so the
    prefix is limited to 6 characters.  ``astropy`` upper-cases keywords as it
    writes them, so a lower-case prefix would write keywords that the prefix
    then fails to match on reading.

    A prefix also cannot be the stem of a family of standard keywords that end
    in a number, such as ``NAXIS`` (``NAXIS1``, ``NAXIS2``) or ``CTYPE``:
    :func:`BitMask.parse_header` reads every keyword made of the prefix and a
    number, so it would read those as bit definitions.  The families refused
    are those of the FITS standard (array axes, table columns and random
    groups), of the FITS WCS papers (in image headers, binary tables and pixel
    lists, including the ``PCi_j`` forms) and of the SIP distortion convention
    (``A_p_q``), which :mod:`astropy.wcs` reads.

    Parameters
    ----------
    prefix : str
        The keyword prefix.

    Returns
    -------
    str, None
        None if the prefix is valid, otherwise a description of the problem.
    """
    if not isinstance(prefix, str) or re.fullmatch(r"[A-Z0-9_-]{1,6}", prefix) is None:
        return (
            f"The header keyword prefix {prefix!r} is invalid: it must be 1 to 6 "
            "characters, each an upper-case letter, digit, hyphen or underscore, so "
            "that the prefix plus a two-digit bit number is a valid 8-character FITS "
            "keyword."
        )
    stems = (
        # The FITS standard: array axes, table columns and random groups.
        r"NAXIS",
        r"T(BCOL|FORM|TYPE|UNIT|SCAL|ZERO|NULL|DISP|DIM|DMIN|DMAX|LMIN|LMAX)",
        r"P(TYPE|SCAL|ZERO)",
        # The WCS papers: image headers, binary tables and pixel lists.
        r"C(TYPE|UNIT|RPIX|RVAL|DELT|ROTA|RDER|SYER|NAME)",  # codespell:ignore delt
        r"TC(TYP|UNI|RPX|RVL|DLT|ROT|RDE|SYE|NAM)",  # codespell:ignore nam
        r"[0-9]+C(TYP|UNI|RPX|RVL|DLT|ROT|RDE|SYE|NAM)",  # codespell:ignore nam
        r"(PC|CD|PV|PS|TP|TC|TV|TS)[0-9]+_",
        # SIP distortion coefficients.
        r"(A|B|AP|BP)_[0-9]+_",
    )
    if any(re.fullmatch(stem, prefix) is not None for stem in stems):
        return (
            f"The header keyword prefix {prefix!r} is the stem of standard FITS "
            f"keywords ({prefix}1, {prefix}2, ...) that a header may already hold, "
            "which would be read as bit definitions.  Choose another prefix."
        )
    return None


def _name_problem(name, reserved):
    """
    Describe what, if anything, makes a bit name invalid.

    Each bit becomes an attribute of its class, so a name must be a Python
    identifier that is not a keyword, and must not be the name of a public
    attribute of :class:`BitMask`, which the bit would otherwise replace.  It
    must not begin with an underscore either, which keeps bits clear of the
    private attributes, present and future, of :class:`BitMask` and its
    subclasses.  It is limited to 68 characters, the longest string value
    that fits on a single FITS card, where :func:`BitMask.to_header` records
    it.

    Parameters
    ----------
    name : object
        The declared bit name.
    reserved : set
        Names a bit cannot take.

    Returns
    -------
    str, None
        None if the name is valid, otherwise a description of the problem.
    """
    if not isinstance(name, str) or not name.isidentifier() or iskeyword(name):
        return f"the bit name {name!r} is not a Python identifier"
    if name.startswith("_"):
        return f"the bit name {name!r} begins with an underscore"
    if len(name) > 68:
        return (
            f"the bit name {name!r} is {len(name)} characters long; at most 68 are "
            "allowed"
        )
    if name in reserved:
        return (
            f"the bit name {name!r} is the name of a BitMask attribute, which the bit "
            "would replace"
        )
    return None


def _fits_comment(keyword, value, comment):
    """
    Truncate a comment so that it fits on a single FITS card.

    A FITS card is 80 characters, and :mod:`astropy.io.fits` truncates an
    over-long comment with a warning rather than wrapping it.  Truncating here
    instead makes the loss explicit and keeps the warning out of ordinary
    output.

    The comment is a convenience: the authoritative description of a bit is
    the class declaration, and what a file actually *needs* in order to
    interpret a mask is the name-to-value mapping, which is the card's value
    rather than its comment.

    Parameters
    ----------
    keyword : str
        The header keyword.
    value : str
        The string value of the card.
    comment : str
        The desired comment.

    Returns
    -------
    str
        The comment, truncated with an ellipsis if it would not fit, or empty
        if a long value leaves no room for even an ellipsis.
    """
    # Fixed-format card layout: the keyword occupies columns 1-8, '= '
    # columns 9-10, and the value field is padded out to column 30 before
    # ' / ' and the comment.  A string value is itself padded to 8 characters
    # inside quotes.  The card is 80 characters in all.
    quoted = max(len(value), 8) + 2
    overhead = 8 + len("= ") + max(20, quoted) + len(" / ")
    available = 80 - overhead
    if len(comment) <= available:
        return comment
    if available <= len("..."):
        return ""
    return comment[: available - 3] + "..."


def _selector_operand_error(operation):
    """
    Return the error raised when a selector is used as an integer.

    Parameters
    ----------
    operation : str
        The operation attempted, for the message.

    Returns
    -------
    TypeError
        The error to raise.
    """
    return TypeError(
        f"A BitSelector cannot be used in {operation} with mask values, since "
        "comparing or combining raw values with bits by value is error-prone.  Test "
        "the values with flagged(values, flag=selector), or use int(selector) if the "
        "combined value is really needed."
    )


def _any_set(values, combined):
    """
    Determine where any of the bits of a combined value is set.

    Parameters
    ----------
    values : int, :class:`numpy.integer`, :class:`numpy.ndarray`
        The mask values.
    combined : int, :class:`numpy.integer`
        The bits to test, typed to match ``values``.

    Returns
    -------
    bool, :class:`numpy.bool`, :class:`numpy.ndarray`
        True where any of the bits is set.
    """
    if not isinstance(values, np.ndarray):
        return (values & combined) != 0
    # NOTE: Writing the bitwise AND straight into a boolean array casts each
    # result to True where it is non-zero, in one pass with no integer
    # temporary.  This is numpy-specific (out= and casting=), and is what
    # astropy's bitfield_to_boolean_mask does.
    out = np.empty(values.shape, dtype=bool)
    np.bitwise_and(values, combined, out=out, casting="unsafe")
    return out


def _and_not(selected, rejected):
    """
    Combine a selection with a rejection: true where the first is true and the
    second is not.

    Parameters
    ----------
    selected : bool, :class:`numpy.bool`, :class:`numpy.ndarray`
        The selection.  A boolean array is changed in place.
    rejected : bool, :class:`numpy.bool`, :class:`numpy.ndarray`
        The rejection, with the same shape.

    Returns
    -------
    bool, :class:`numpy.bool`, :class:`numpy.ndarray`
        The combination.
    """
    if isinstance(selected, np.ndarray):
        selected &= ~rejected
        return selected
    return selected and not rejected


def _require_integer_type(values):
    """
    Refuse mask values of a non-integer type.

    Parameters
    ----------
    values : :class:`numpy.ndarray`, :class:`numpy.integer`
        The values.

    Raises
    ------
    BitMaskError
        Raised if the values do not have an integer type.
    """
    if values.dtype.kind not in "iu":
        raise BitMaskError(
            f"Mask values must have an integer type, not {values.dtype}."
        )


def _require_single_integer(value):
    """
    Refuse anything but a single Python or :mod:`numpy` integer.

    Parameters
    ----------
    value : object
        The value.

    Raises
    ------
    BitMaskError
        Raised if ``value`` is not an integer, or is a boolean.
    """
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, np.integer)):
        raise BitMaskError(f"Expected a single integer, got {type(value).__name__}.")


def _require_same_class(bitmask, item):
    """
    Refuse a mask or selector of a class other than a given one.

    Masks and selectors of different classes are never combined, even when
    the classes declare the same bits, since each class is its own bit
    definition.

    Parameters
    ----------
    bitmask : type
        The :class:`BitMask` subclass expected.
    item : :class:`BitMask`, :class:`BitSelector`
        The mask or selector.

    Raises
    ------
    BitMaskError
        Raised if ``item`` belongs to another class.
    """
    if isinstance(item, BitSelector):
        other = item.bitmask
        described = f"The selector {item!r}"
    else:
        other = type(item)
        described = f"A mask of {other.__name__}"
    if other is not bitmask:
        raise BitMaskError(
            f"{described} cannot be used with {bitmask.__name__}: they are different "
            "bit definitions."
        )


def _term_string(term):
    """
    Return one term of a selector as it appears in a selection string.

    Parameters
    ----------
    term : str, :class:`BitSelector`
        A bit name, or a selector used as a term.

    Returns
    -------
    str
        The name, or the selector's string in parentheses.
    """
    return term if isinstance(term, str) else f"({term})"


def _term_sort_key(bitmask, term):
    """
    Return the key that puts the terms of a selector in their canonical order.

    Bit names come first, in bit order, followed by selectors, in the order of
    their strings.

    Parameters
    ----------
    bitmask : type
        The :class:`BitMask` subclass of the selector.
    term : str, :class:`BitSelector`
        A bit name, or a selector used as a term.

    Returns
    -------
    tuple
        The sort key.
    """
    if isinstance(term, str):
        return (0, bitmask.bit(term), "")
    return (1, 0, str(term))


def _normalized_terms(bitmask, kind, items):
    """
    Return the terms of a selector in canonical form.

    Iterables are flattened into separate terms.  A selector used as a term
    with no "none of" part is replaced by its own terms if it combines them in
    the same way (``A | (B | C)`` is ``A | B | C``) or has only one.  Repeated
    terms are dropped, and the rest sorted (see :func:`_term_sort_key`).

    Parameters
    ----------
    bitmask : type
        The :class:`BitMask` subclass of the selector.
    kind : {"any", "all", "odd"}
        How the terms are combined.
    items : str, :class:`BitSelector`, iterable
        The terms as given.

    Returns
    -------
    tuple
        The terms.

    Raises
    ------
    BitMaskError
        Raised if a name is not a bit of ``bitmask``, or a term is repeated in
        ``odd_of``, where repeats cancel, or in ``all_of`` so that only one
        different term is left, or a selector belongs to another class.
    """
    flat = []
    pending = list(_flatten_terms(bitmask, items))
    while len(pending) > 0:
        term = pending.pop(0)
        if (
            isinstance(term, BitSelector)
            and len(term._none_of) == 0
            and (term._kind == kind or len(term._terms) == 1)
        ):
            pending[0:0] = list(term._terms)
        else:
            flat.append(term)
    unique = list(dict.fromkeys(flat))
    if kind != "any" and len(unique) < len(flat):
        repeated = next(term for i, term in enumerate(flat) if term in flat[:i])
        if kind == "odd":
            raise BitMaskError(
                f"{_term_string(repeated)} appears more than once in odd_of().  "
                "Repeated terms cancel in an odd count, so leave them out."
            )
        if len(unique) < 2:
            raise BitMaskError(
                f"{_term_string(repeated)} appears more than once in all_of(), which "
                "needs at least two different terms."
            )
    return tuple(sorted(unique, key=lambda term: _term_sort_key(bitmask, term)))


def _too_few_terms_error(kind, terms):
    """
    Return the error raised when ``all_of`` or ``odd_of`` has one term or none.

    Parameters
    ----------
    kind : {"all", "odd"}
        How the terms were to be combined.
    terms : tuple
        The terms given, after normalization.

    Returns
    -------
    BitMaskError
        The error to raise.
    """
    method = f"{kind}_of"
    if len(terms) == 0:
        return BitMaskError(f"{method}() needs at least two terms.")
    term = terms[0]
    message = (
        f"{method}() needs at least two different terms, but was given only "
        f"{_term_string(term)}, which is a selection by itself."
    )
    if isinstance(term, BitSelector) and term._bit_names() is not None:
        listed = ", ".join(repr(name) for name in term._bit_names())
        message += f"  To combine its bits, list them: {method}({listed})."
    return BitMaskError(message)


def _rebuild_selector(bitmask, kind, terms, none_of):
    """
    Rebuild a pickled selector.

    Parameters
    ----------
    bitmask : type
        The :class:`BitMask` subclass of the selector.
    kind : {"any", "all", "odd"}
        How the terms are combined.
    terms : tuple
        The terms.
    none_of : tuple
        The terms of the "none of" part.

    Returns
    -------
    :class:`BitSelector`
        The selector.
    """
    return BitSelector._create(bitmask, kind, terms, none_of=none_of)


class BitSelector:
    """
    A selection of bits of one :class:`BitMask` class.

    A selector says which elements of a mask a method tests, or which bits it
    sets.  It is a logical expression over the bits of an element.  Most
    selections are written as selection strings, which :func:`BitMask.flagged`
    and :func:`BitMask.consolidate` accept as they are and
    :func:`BitMask.parse` turns into a selector.  A selector is built in code
    from a mask class, with its bit attributes and methods:

    .. code-block:: python

        B = ImageBitMask
        B.SATURATED  # one bit
        B.SATURATED | B.COSMICRAY  # either bit
        B.any_of()  # any declared bit
        B.any_of().without(B.USER)  # any declared bit except USER
        B.any_of(B.SATURATED, B.BPM).none_of(B.COSMICRAY)  # ... but no cosmic ray
        B.parse("(SATURATED | BPM) &! COSMICRAY")  # the same
        B.all_of(B.SATURATED, B.COSMICRAY)  # both bits
        B.odd_of(B.SATURATED, B.COSMICRAY)  # one of them, but not both
        B.from_value(24)  # the bits of a raw value

    The constructor builds the same selectors: ``BitSelector(B, all_of=["SATURATED",
    "COSMICRAY"])`` is ``B.all_of("SATURATED", "COSMICRAY")``.

    A selector holds terms, which are bit names or other selectors, and
    requires any of them, all of them, or an odd number of them to be true of
    an element; it may also hold a "none of" part, terms none of which may be
    true.  A selector that is a plain set of bit names (any of them, with no
    "none of" part) also says which bits to set, clear or toggle.

    A selector must be able to select something: one that provably selects no
    element, such as ``B.SATURATED.none_of(B.SATURATED)``, raises
    :class:`BitMaskError`, since it is almost certainly a mistake.

    A selector is deliberately not an integer: comparing or combining it with
    raw mask values (``raw == B.SATURATED``, ``raw & B.SATURATED``) raises
    :class:`TypeError`, since testing a value for equality is a common
    mistake.  ``int(selector)`` gives the combined value of a set of bits, for
    interfacing with other code.

    ``str(selector)`` gives the selection as a string that
    :func:`BitMask.parse` reads back into an equal selector.  Two selectors
    are equal when they belong to the same class and have the same structure,
    after nested terms combined in the same way are flattened and the terms
    sorted; ``A & (B | C)`` and ``(A & B) | (A & C)`` select the same elements
    but are not equal.  A selector is hashable, and pickles by its class and
    its terms.

    Parameters
    ----------
    bitmask : type
        The :class:`BitMask` subclass whose bits are selected.
    any_of : str, :class:`BitSelector`, iterable, optional
        The terms of which at least one must be true: bit names, selectors, or
        iterables of either, which are flattened.
    all_of : str, :class:`BitSelector`, iterable, optional
        The terms all of which must be true, at least two different ones, in
        the same forms.
    odd_of : str, :class:`BitSelector`, iterable, optional
        The terms of which an odd number must be true, at least two, none
        repeated, in the same forms.
    none_of : str, :class:`BitSelector`, iterable, optional
        The terms none of which may be true, in the same forms.

    Only one of ``any_of``, ``all_of`` and ``odd_of`` may be given; a selector
    given as a term combines them.

    Raises
    ------
    BitMaskError
        Raised if more than one of ``any_of``, ``all_of`` and ``odd_of`` is
        given, no term is given, a name is not a bit of ``bitmask``, a term
        is a selection string rather than a bit name, a selector of another
        class is given, ``all_of`` or ``odd_of`` has too few terms, or the
        selector provably selects nothing.
    TypeError
        Raised if ``bitmask`` is not a :class:`BitMask` subclass.
    """

    __slots__ = ("_bitmask", "_kind", "_none_of", "_terms")

    # NOTE: BitMask builds selectors with the public constructor and uses
    # only two private methods, its side of the interface: _matches(values),
    # to evaluate a selection, and _bit_names(), to read the names of a plain
    # set.  Nothing outside this class and its own module-level helpers reads
    # the attributes above.  This class uses only the public interface of
    # BitMask, directly or through the shared module-level helpers.

    # numpy defers every operation with a selector to the selector's own
    # operators, which raise, rather than treating it as an object scalar.
    __array_ufunc__ = None

    def __init__(self, bitmask, any_of=None, *, all_of=None, odd_of=None, none_of=()):
        given = [
            (kind, terms)
            for kind, terms in (("any", any_of), ("all", all_of), ("odd", odd_of))
            if terms is not None
        ]
        if len(given) > 1:
            raise BitMaskError(
                "Give only one of any_of, all_of and odd_of.  To combine them, give a "
                "selector as a term, such as any_of=[B.all_of('A', 'B'), 'C']."
            )
        kind, terms = given[0] if len(given) == 1 else ("any", ())
        self._build(bitmask, kind, terms, none_of)

    @classmethod
    def _create(cls, bitmask, kind, terms, none_of=()):
        """
        Return a selector combining terms in one of the three ways.

        Parameters
        ----------
        bitmask : type
            The :class:`BitMask` subclass whose bits are selected.
        kind : {"any", "all", "odd"}
            Whether any of the terms, all of them, or an odd number of them
            must be true.
        terms : str, :class:`BitSelector`, iterable
            The terms.
        none_of : str, :class:`BitSelector`, iterable, optional
            The terms none of which may be true.

        Returns
        -------
        :class:`BitSelector`
            The selector.
        """
        selector = object.__new__(cls)
        selector._build(bitmask, kind, terms, none_of)
        return selector

    def _build(self, bitmask, kind, terms, none_of):
        """
        Set up a new selector, in canonical form, and check it.

        Parameters
        ----------
        bitmask : type
            The :class:`BitMask` subclass whose bits are selected.
        kind : {"any", "all", "odd"}
            How the terms are combined.
        terms : str, :class:`BitSelector`, iterable
            The terms.
        none_of : str, :class:`BitSelector`, iterable
            The terms none of which may be true.

        Raises
        ------
        BitMaskError
            Raised if a name is not a bit of ``bitmask``, ``all_of`` or
            ``odd_of`` has fewer than two different terms, a selector of
            another class is given, or the selector provably selects nothing.
        TypeError
            Raised if ``bitmask`` is not a :class:`BitMask` subclass.
        """
        if not isinstance(bitmask, type) or not issubclass(bitmask, BitMask):
            raise TypeError(f"Expected a BitMask subclass, got {bitmask!r}.")
        terms = _normalized_terms(bitmask, kind, terms)
        none_of = _normalized_terms(bitmask, "any", none_of)
        if kind != "any" and len(terms) < 2:
            raise _too_few_terms_error(kind, terms)
        if len(terms) == 1 and isinstance(terms[0], BitSelector):
            # any_of(X) is X, with any "none of" part added to X's own.
            inner = terms[0]
            kind, terms = inner._kind, inner._terms
            none_of = _normalized_terms(bitmask, "any", (inner._none_of, none_of))
        if len(terms) == 0:
            raise BitMaskError("The selection tests no bits, so it selects nothing.")
        self._bitmask = bitmask
        self._kind = kind
        self._terms = terms
        self._none_of = none_of
        if self._selects_nothing():
            raise BitMaskError(f"{self} selects nothing: no element can match it.")

    @property
    def bitmask(self):
        """
        The :class:`BitMask` subclass whose bits are selected.
        """
        return self._bitmask

    def _bit_names(self):
        """
        Return the bit names of a selector that is a plain set of them.

        This is part of the interface :class:`BitMask` uses (see the class
        notes).

        Returns
        -------
        tuple, None
            The names, in bit order, if the selector requires any of its
            terms, all of which are bit names, and has no "none of" part;
            otherwise None.
        """
        is_set = (
            self._kind == "any"
            and len(self._none_of) == 0
            and all(isinstance(term, str) for term in self._terms)
        )
        return self._terms if is_set else None

    def _names_used(self):
        """
        Return every bit name this selector refers to.

        Returns
        -------
        set
            The names, from its terms and its "none of" part, at any depth.
        """
        names = set()
        for term in (*self._terms, *self._none_of):
            names |= {term} if isinstance(term, str) else term._names_used()
        return names

    def _matches(self, values):
        """
        Determine where raw mask values meet this selection.

        This is part of the interface :class:`BitMask` uses (see the class
        notes).

        Parameters
        ----------
        values : int, :class:`numpy.integer`, :class:`numpy.ndarray`
            The values, normalized by :func:`BitMask._values`.

        Returns
        -------
        bool, :class:`numpy.bool`, :class:`numpy.ndarray`
            True where the selection is met.  An array is newly created.

        Raises
        ------
        BitMaskError
            Raised if a bit does not fit in the values' type.
        """
        bitmask = self._bitmask
        names = [term for term in self._terms if isinstance(term, str)]
        parts = []
        if len(names) > 0:
            if self._kind == "any":
                parts.append(_any_set(values, _combined_value(bitmask, names, values)))
            elif self._kind == "all":
                combined = _combined_value(bitmask, names, values)
                parts.append((values & combined) == combined)
            else:
                parts.extend(
                    _any_set(values, _bit_value(bitmask, name, values))
                    for name in names
                )
        parts.extend(
            term._matches(values)
            for term in self._terms
            if isinstance(term, BitSelector)
        )
        combine = {"any": operator.or_, "all": operator.and_, "odd": operator.xor}
        out = functools.reduce(combine[self._kind], parts)
        rejected = [term for term in self._none_of if isinstance(term, str)]
        if len(rejected) > 0:
            out = _and_not(
                out, _any_set(values, _combined_value(bitmask, rejected, values))
            )
        for term in self._none_of:
            if isinstance(term, BitSelector):
                out = _and_not(out, term._matches(values))
        return out

    def _selects_nothing(self):
        """
        Determine whether this selector provably selects no element.

        A selector whose terms and "none of" part are all bit names is decided
        directly.  Any other is evaluated for every combination of the bits
        it refers to, apart from bits its "none of" part names directly: an
        element with one of those set is never selected, so they are held at
        zero.  That decides it when at most 16 bits are left (65,536
        combinations); a selector with more is accepted unchecked.

        Returns
        -------
        bool
            True if no element can meet the selection.
        """
        terms, rejected = set(self._terms), set(self._none_of)
        if all(isinstance(term, str) for term in (*terms, *rejected)):
            if self._kind == "all":
                return len(terms & rejected) > 0
            # An element with just one tested bit that is not rejected is
            # selected, by "any" and by "odd" alike.
            return terms <= rejected
        names = sorted(self._names_used() - rejected, key=self._bitmask.bit)
        if len(names) > 16:
            return False
        combinations = np.arange(1 << len(names), dtype=np.uint64)
        values = np.zeros_like(combinations)
        for index, name in enumerate(names):
            bit = (combinations >> np.uint64(index)) & np.uint64(1)
            values |= bit << np.uint64(self._bitmask.bit(name))
        return not np.any(self._matches(values))

    def without(self, *bits):
        """
        Return a selector that no longer tests the given bits.

        An element with one of these bits set can still be selected for
        another bit.  To reject elements that have a bit set, use
        :func:`none_of`.  This works only on a selector that tests any of a
        set of bit names (with or without a "none of" part), since only there
        is removing a bit well defined.

        Parameters
        ----------
        *bits : str, :class:`BitSelector`, iterable
            The bits to remove: names, selectors that are plain sets of names,
            or iterables of either.

        Returns
        -------
        :class:`BitSelector`
            The new selector.

        Raises
        ------
        BitMaskError
            Raised if this selector is not a set of bit names, a selector given
            is not one either, or no bit would be left to test.
        """
        if self._kind != "any" or not all(isinstance(t, str) for t in self._terms):
            raise BitMaskError(
                f"without() removes bits from a set of bit names, which {self} is "
                "not.  Use none_of() to reject elements where a term is true."
            )
        removed = set(_names(self.bitmask, bits))
        return BitSelector._create(
            self._bitmask,
            "any",
            [term for term in self._terms if term not in removed],
            none_of=self._none_of,
        )

    def none_of(self, *terms):
        """
        Return a selector that rejects elements where any of the given terms
        is true.

        An element where one of these terms is true is never selected, whatever
        other bits it has.

        Parameters
        ----------
        *terms : str, :class:`BitSelector`, iterable
            The terms none of which may be true: bit names, selectors, or
            iterables of either.  ``none_of("A", "B")`` rejects elements with
            either bit set, and ``none_of(B.all_of("A", "B"))`` only those with
            both.

        Returns
        -------
        :class:`BitSelector`
            The new selector.
        """
        return BitSelector._create(
            self._bitmask, self._kind, self._terms, none_of=(self._none_of, terms)
        )

    def _value(self, names):
        """
        Return the combined value of some bits as a Python ``int``.

        Parameters
        ----------
        names : iterable
            Bit names.

        Returns
        -------
        int
            The value with exactly those bits set.
        """
        value = 0
        for name in names:
            value |= 1 << self._bitmask.bit(name)
        return value

    def __int__(self):
        if self._bit_names() is None:
            raise TypeError(
                f"{self} is not a set of bit names, so it has no single value."
            )
        return self._value(self._terms)

    def __or__(self, other):
        if not isinstance(other, BitSelector):
            raise _selector_operand_error("'|'")
        _require_same_class(self._bitmask, other)
        return BitSelector._create(self._bitmask, "any", (self, other))

    def __ror__(self, other):
        raise _selector_operand_error("'|'")

    def __and__(self, other):
        raise _selector_operand_error("'&'")

    __rand__ = __and__

    def __xor__(self, other):
        raise _selector_operand_error("'^'")

    __rxor__ = __xor__

    def __eq__(self, other):
        if isinstance(other, BitSelector):
            return (
                other._bitmask is self._bitmask
                and other._kind == self._kind
                and other._terms == self._terms
                and other._none_of == self._none_of
            )
        if isinstance(other, (int, np.integer, np.ndarray, BitMask, BitPlane)):
            raise _selector_operand_error("a comparison")
        return False

    def __ne__(self, other):
        return not self == other

    def __hash__(self):
        return hash((self._bitmask, self._kind, self._terms, self._none_of))

    def __reduce__(self):
        return (
            _rebuild_selector,
            (self._bitmask, self._kind, self._terms, self._none_of),
        )

    def __str__(self):
        symbol = {"any": " | ", "all": " & ", "odd": " ^ "}[self._kind]
        out = symbol.join(_term_string(term) for term in self._terms)
        if len(self._none_of) == 0:
            return out
        if len(self._terms) > 1:
            out = f"({out})"
        rejected = " | ".join(_term_string(term) for term in self._none_of)
        if len(self._none_of) > 1:
            rejected = f"({rejected})"
        return f"{out} &! {rejected}"

    def __repr__(self):
        name = self._bitmask.__name__
        names_only = all(isinstance(t, str) for t in (*self._terms, *self._none_of))
        if self._kind != "any" or not names_only:
            return f"<{name}: {self}>"
        out = f"<{name}.{'|'.join(self._terms)}: {bin(self._value(self._terms))}"
        if len(self._none_of) > 0:
            none_of = "|".join(self._none_of)
            out += f", none of {none_of}: {bin(self._value(self._none_of))}"
        return out + ">"


def _unexpected_token(token, expected):
    """
    Describe a token of a selection string that cannot appear where it does.

    Parameters
    ----------
    token : str
        The token.
    expected : str
        What was expected instead, for the message.

    Returns
    -------
    str
        The description, with a hint for the mistakes that are likely.
    """
    if token == "!":
        return "'!' is not a valid operator.  Did you mean '&!' (no space)?"
    if token == "~":
        return (
            "'~' is not accepted, since there are no unary operators.  To leave bits "
            "untested, use '-' (as in '* - USER'); to reject elements that have a "
            "bit set, use '&!'."
        )
    if token in (",", "+"):
        return (
            f"{token!r} is not an operator.  Join bit names with '|' to select "
            "elements with any of them."
        )
    if token[0].isdigit():
        return (
            f"bits are referred to by name, not by value ({token!r}).  Use "
            "from_value() for an integer."
        )
    return f"{token!r} appears where {expected} was expected."


def _parse_term(bitmask, tokens, position):
    """
    Read one term of a selection string: a bit name, ``*``, or an expression
    in parentheses.

    Parameters
    ----------
    bitmask : type
        The :class:`BitMask` subclass whose bits are selected.
    tokens : list
        The tokens of the string.
    position : int
        The index of the term's first token.

    Returns
    -------
    term : str, :class:`BitSelector`
        A bit name, or a selector.
    position : int
        The index of the token after the term.

    Raises
    ------
    BitMaskError
        Raised if the tokens do not form a term.
    """
    expected = "a bit name, '*' or '('"
    if position == len(tokens):
        raise BitMaskError(f"it ends where {expected} was expected.")
    token = tokens[position]
    if token == "(":
        term, position = _parse_expression(bitmask, tokens, position + 1)
        if position == len(tokens):
            raise BitMaskError("a '(' is never closed.")
        return term, position + 1
    if token == "*":
        return bitmask.any_of(), position + 1
    if token.isidentifier():
        return token, position + 1
    raise BitMaskError(_unexpected_token(token, expected))


def _parse_expression(bitmask, tokens, position):
    """
    Read terms joined by one operator, up to a closing parenthesis or the end.

    Different operators cannot be mixed without parentheses, so that every
    accepted string reads the same way to every reader.

    Parameters
    ----------
    bitmask : type
        The :class:`BitMask` subclass whose bits are selected.
    tokens : list
        The tokens of the string.
    position : int
        The index of the expression's first token.

    Returns
    -------
    expression : str, :class:`BitSelector`
        A bit name, if the expression is just one, or a selector.
    position : int
        The index of the token after the expression: a ``)``, or the end.

    Raises
    ------
    BitMaskError
        Raised if the tokens do not form an expression, or the selection it
        describes is refused.
    """
    term, position = _parse_term(bitmask, tokens, position)
    terms = [term]
    operation = None
    while position < len(tokens) and tokens[position] != ")":
        token = tokens[position]
        if token not in ("|", "&", "^", "&!", "-"):
            if token.isidentifier() or token in ("*", "("):
                raise BitMaskError(
                    f"an operator is needed between {tokens[position - 1]!r} and "
                    f"{token!r}."
                )
            raise BitMaskError(_unexpected_token(token, "an operator"))
        if operation is not None and token != operation:
            raise BitMaskError(
                f"{operation!r} and {token!r} are mixed without parentheses.  Add "
                "parentheses to say which applies first."
            )
        operation = token
        term, position = _parse_term(bitmask, tokens, position + 1)
        terms.append(term)
    if operation is None:
        return terms[0], position
    if operation == "|":
        return bitmask.any_of(*terms), position
    if operation == "&":
        return bitmask.all_of(*terms), position
    if operation == "^":
        return bitmask.odd_of(*terms), position
    first = terms[0] if isinstance(terms[0], BitSelector) else bitmask.any_of(terms[0])
    if operation == "&!":
        return first.none_of(*terms[1:]), position
    return first.without(*terms[1:]), position


class BitPlane(NDArrayOperatorsMixin):
    """
    One bit of a mask instance, as a lazy boolean array.

    Reading a bit attribute of a mask instance, such as ``mask.SATURATED``,
    returns a plane without computing anything.  It computes only when used:

    - indexed, it tests only the elements selected: ``mask.SATURATED[3, 1]``
      returns a :class:`numpy.bool`, and ``mask.SATURATED[region]`` a boolean
      array;
    - as an array (``np.asarray(plane)``, a ufunc, an operator, ``data[plane]``,
      :func:`any`, :func:`sum`), it computes the whole plane once;
    - assigned to with an index, it sets or clears the bit at that index only:
      ``mask.SATURATED[region] = True``.

    A plane is a **live view**, not a snapshot: it reads the mask's values
    each time it is used, so a change made to the mask after the plane was
    taken is seen.  For a snapshot, use :func:`copy` or ``np.asarray(plane)``.

    Parameters
    ----------
    owner : :class:`BitMask`
        The mask instance.
    name : str
        The name of the bit.
    """

    __slots__ = ("_name", "_owner")

    def __init__(self, owner, name):
        self._owner = owner
        self._name = name

    @property
    def name(self):
        """
        The name of the bit.
        """
        return self._name

    def _array(self):
        """
        Return the owner's integer array, which must exist.

        Returns
        -------
        :class:`numpy.ndarray`
            The owner's values.
        """
        return self._owner._require_array()

    def __getitem__(self, item):
        values = self._array()[item]
        return (values & _bit_value(type(self._owner), self._name, values)) != 0

    def __setitem__(self, item, value):
        self._owner._set_bit(self._name, item, value)

    def __array__(self, dtype=None, copy=None):
        if copy is False:
            raise ValueError(
                "A bit plane is computed, so it cannot be returned without a copy."
            )
        plane = type(self._owner).flagged(self._array(), flag=self._name)
        return plane if dtype is None else plane.astype(dtype)

    def __array_ufunc__(self, ufunc, method, *inputs, **kwargs):
        out = kwargs.get("out", ())
        if any(isinstance(x, BitMask) for x in (*inputs, *out)):
            # A mask decides what may be combined with it.
            return NotImplemented
        if any(isinstance(x, BitPlane) for x in out):
            raise BitMaskError(
                "A bit plane is computed, so it cannot hold the result of "
                f"{ufunc.__name__}.  Assign to mask.BIT[...] instead."
            )
        return getattr(ufunc, method)(*_plain_operands(inputs), **kwargs)

    @property
    def shape(self):
        """
        The shape of the mask.
        """
        return self._array().shape

    @property
    def ndim(self):
        """
        The number of dimensions of the mask.
        """
        return self._array().ndim

    @property
    def size(self):
        """
        The number of elements of the mask.
        """
        return self._array().size

    @property
    def dtype(self):
        """
        The type of the plane's elements, always :class:`bool`.
        """
        return np.dtype(bool)

    def __len__(self):
        return len(self._array())

    def __iter__(self):
        return iter(np.asarray(self))

    def __bool__(self):
        return bool(np.asarray(self))

    def any(self, *args, **kwargs):
        """
        Test whether the bit is set anywhere; see :meth:`numpy.ndarray.any`.
        """
        return np.asarray(self).any(*args, **kwargs)

    def all(self, *args, **kwargs):
        """
        Test whether the bit is set everywhere; see :meth:`numpy.ndarray.all`.
        """
        return np.asarray(self).all(*args, **kwargs)

    def sum(self, *args, **kwargs):
        """
        Count the elements with the bit set; see :meth:`numpy.ndarray.sum`.
        """
        return np.asarray(self).sum(*args, **kwargs)

    def nonzero(self):
        """
        Return the indices where the bit is set; see
        :meth:`numpy.ndarray.nonzero`.
        """
        return np.asarray(self).nonzero()

    def copy(self):
        """
        Return the plane computed now, as a boolean :class:`numpy.ndarray`.
        """
        return np.asarray(self)

    def __repr__(self):
        return (
            f"BitPlane({type(self._owner).__name__}.{self._name}, {np.asarray(self)!r})"
        )


class _BitAttribute:
    """
    The class attribute generated for each declared bit.

    Read on the class, it returns a :class:`BitSelector` for the bit.  Read on
    an instance, it returns a :class:`BitPlane`.  Assigned on an instance, it
    sets the bit where the value is True and clears it elsewhere.

    Parameters
    ----------
    name : str
        The name of the bit.
    description : str
        The description of the bit, which becomes the attribute's docstring.
    """

    def __init__(self, name, description):
        self.name = name
        self.__doc__ = description

    def __get__(self, instance, owner=None):
        _owner = type(instance) if owner is None else owner
        # A subclass may declare its own bits; a bit it inherited the
        # attribute of but did not declare is not one of its bits.
        if self.name not in _owner.bits:
            raise AttributeError(f"{_owner.__name__} has no bit {self.name!r}.")
        if instance is None:
            return BitSelector(_owner, any_of=self.name)
        return BitPlane(instance, self.name)

    def __set__(self, instance, value):
        instance._set_bit(self.name, Ellipsis, value)

    def __delete__(self, instance):
        raise AttributeError(f"The bit {self.name!r} cannot be deleted.")


def _is_bit_attribute(cls, name):
    """
    Determine whether a name is a bit attribute of a class or its bases.

    Parameters
    ----------
    cls : type
        The class.
    name : str
        The attribute name.

    Returns
    -------
    bool
        True if the attribute found for ``name`` is a bit attribute.
    """
    for base in cls.__mro__:
        if name in base.__dict__:
            return isinstance(base.__dict__[name], _BitAttribute)
    return False


def _plain_operands(obj):
    """
    Replace masks and bit planes with plain arrays, for :mod:`numpy`.

    A mask becomes its integer array and a bit plane its boolean array.
    Lists, tuples and dictionaries are searched, so that functions taking a
    sequence of arrays, such as :func:`numpy.concatenate`, see them too.

    Parameters
    ----------
    obj : object
        An operand, or a list, tuple or dictionary of operands.

    Returns
    -------
    object
        ``obj``, with every mask and bit plane replaced.
    """
    if isinstance(obj, BitMask):
        return obj._require_array()
    if isinstance(obj, BitPlane):
        return np.asarray(obj)
    if isinstance(obj, (list, tuple)):
        return type(obj)(_plain_operands(x) for x in obj)
    if isinstance(obj, dict):
        return {key: _plain_operands(value) for key, value in obj.items()}
    return obj


def _describe_operand(obj):
    """
    Describe an operand for an error message.

    Parameters
    ----------
    obj : object
        The operand.

    Returns
    -------
    str
        A short description, such as ``"an array of bool"``.
    """
    if isinstance(obj, BitPlane):
        return "a BitPlane, which is boolean"
    if isinstance(obj, np.ndarray):
        return f"an array of {obj.dtype}"
    if isinstance(obj, (int, np.integer)) and not isinstance(obj, bool):
        return f"the raw value {int(obj)}"
    return f"an object of type {type(obj).__name__}"


def _is_flag_iterable(item):
    """
    Tell whether a ``flag`` item is an iterable to expand into its items.

    Lists, tuples, sets and other iterables of names or selectors are
    expanded.  An array is expanded only if it holds strings or objects: an
    array of numbers or booleans, a :class:`BitPlane` or a mask says nothing
    about which bits are meant, however it is iterated.

    Parameters
    ----------
    item : object
        An item of a ``flag`` argument that is not a name or a selector.

    Returns
    -------
    bool
        True if the item is to be expanded.
    """
    if isinstance(item, (BitPlane, BitMask, np.generic)):
        return False
    if isinstance(item, np.ndarray):
        return item.dtype.kind in "UO"
    try:
        iter(item)
    except TypeError:
        return False
    return True


def _flag_type_error(bitmask, item):
    """
    Explain why an item cannot be used in a ``flag`` argument.

    Parameters
    ----------
    bitmask : type
        The :class:`BitMask` subclass the bits were meant for.
    item : object
        The item, which is not a name, a selector or an iterable of them.

    Returns
    -------
    str
        The error message.
    """
    message = (
        "A flag must be a bit name, a BitSelector or a list of them, not "
        f"{_describe_operand(item)}."
    )
    is_boolean = isinstance(item, (bool, BitPlane)) or (
        isinstance(item, (np.ndarray, np.generic)) and item.dtype == bool
    )
    if is_boolean:
        example = "NAME" if len(bitmask.keys()) == 0 else bitmask.keys()[0]
        message += (
            "  On a mask instance, a bit attribute is a BitPlane of booleans, not a "
            "selector; take selectors from the class, such as "
            f"{bitmask.__name__}.{example}."
        )
    elif isinstance(item, (int, np.integer)) and not isinstance(item, bool):
        message += (
            f"  Use {bitmask.__name__}.from_value() for the bits of an integer value."
        )
    return message


# Helpers that both BitMask and BitSelector use.  Each takes the BitMask
# subclass and uses only its public interface (bits, bit() and its name), so
# that neither class reaches into the other.


def _bit_list(bitmask):
    """
    List the declared bits for an error message.

    Retired bits are included, since they can still be named in a
    selection, and marked, since they cannot be set.

    Parameters
    ----------
    bitmask : type
        The :class:`BitMask` subclass.

    Returns
    -------
    str
        The names in bit order, such as ``"NODATA, BPM, OLDFLAG
        (retired)"``, or ``"none"``.
    """
    names = [
        f"{key} (retired)" if bit.retired else key for key, bit in bitmask.bits.items()
    ]
    return "none" if len(names) == 0 else ", ".join(names)


def _is_selection_string(text):
    """
    Tell whether a string is a selection string rather than a single name.

    Parameters
    ----------
    text : str
        The string.

    Returns
    -------
    bool
        True if the string holds anything but word characters, such as an
        operator, a parenthesis, ``*`` or a space.  A string of word
        characters alone is taken as a name, even if no bit has it, so that
        an unknown name is reported as one.
    """
    return re.fullmatch(r"\w*", text) is None


def _flatten_terms(bitmask, bits):
    """
    Flatten terms given as names, selectors or iterables into a list.

    Parameters
    ----------
    bitmask : type
        The :class:`BitMask` subclass.
    bits : str, :class:`BitSelector`, iterable
        Bit names, selectors, or iterables of either.

    Returns
    -------
    list
        The names and selectors, in the order given.

    Raises
    ------
    BitMaskError
        Raised if a name is not a bit of ``bitmask``, a string is a selection
        string rather than a name, a selector belongs to another class, or an
        item is neither a name, a selector nor an iterable of them (for
        example, a number or a boolean array).
    """
    terms = []
    pending = [bits]
    while len(pending) > 0:
        item = pending.pop(0)
        if isinstance(item, str):
            terms.append(item)
        elif isinstance(item, BitSelector):
            _require_same_class(bitmask, item)
            terms.append(item)
        elif _is_flag_iterable(item):
            pending[0:0] = list(item)
        else:
            raise BitMaskError(_flag_type_error(bitmask, item))
    strings = [t for t in terms if isinstance(t, str) and _is_selection_string(t)]
    if len(strings) > 0:
        raise BitMaskError(
            f"These are selection strings, not bit names: {strings}.  Read a "
            f"selection string with {bitmask.__name__}.parse(), or give it by itself "
            "as the flag of flagged() or consolidate()."
        )
    unrecognized = [t for t in terms if isinstance(t, str) and t not in bitmask.bits]
    if len(unrecognized) > 0:
        raise BitMaskError(
            f"Unrecognized bits for {bitmask.__name__}: {unrecognized}.  Valid bits "
            f"are: {_bit_list(bitmask)}."
        )
    return terms


def _names(bitmask, bits):
    """
    Normalize bits given as names, selectors or iterables to a name list.

    Parameters
    ----------
    bitmask : type
        The :class:`BitMask` subclass.
    bits : str, :class:`BitSelector`, iterable
        Bit names, selectors that are plain sets of names, or iterables of
        either.

    Returns
    -------
    list
        The bit names, in the order given, each once.

    Raises
    ------
    BitMaskError
        Raised as by :func:`_flatten_terms`, or if a selector is not a
        plain set of names.
    """
    names = []
    for term in _flatten_terms(bitmask, bits):
        if isinstance(term, str):
            names.append(term)
        elif term._bit_names() is not None:
            names.extend(term._bit_names())
        else:
            raise BitMaskError(
                f"{term} is not a set of bit names, so it cannot be used as a "
                "list of bits."
            )
    return list(dict.fromkeys(names))


def _bit_value(bitmask, flag, value):
    """
    Return the integer with only a named bit set, typed to match a value.

    For a :mod:`numpy` value, the bit is built in the value's own integer
    type.  Built as a Python ``int`` instead, bit 63 is ``2**63``, which
    does not fit in ``int64``, so combining it with an ``int64`` array
    raises an ``OverflowError``.  Built in ``int64``, it is the sign bit,
    and the bitwise operations work on it like any other bit.

    Parameters
    ----------
    bitmask : type
        The :class:`BitMask` subclass.
    flag : str
        The bit name.
    value : int, :class:`numpy.integer`, :class:`numpy.ndarray`
        The value the bit will be combined with.

    Returns
    -------
    int, :class:`numpy.integer`
        The bit, as a Python ``int`` if ``value`` is one and otherwise as
        a scalar of ``value``'s dtype.

    Raises
    ------
    BitMaskError
        Raised if ``value`` is a :mod:`numpy` value of a non-integer type,
        or of an integer type too narrow to hold the bit.
    """
    position = bitmask.bit(flag)
    if not isinstance(value, (np.ndarray, np.integer)):
        # A Python int has unlimited precision, so the shift cannot
        # overflow.
        return 1 << position
    _require_integer_type(value)
    # The shift itself does not check: past the width of the type it
    # silently gives zero, which would make the bit read as never set.
    if position >= np.iinfo(value.dtype).bits:
        raise BitMaskError(
            f"{flag} is bit {position} of {bitmask.__name__}, which does not fit in a "
            f"value of type {value.dtype}.  Use {bitmask.__name__}.minimum_dtype() or "
            "wider."
        )
    return value.dtype.type(1) << value.dtype.type(position)


def _combined_value(bitmask, names, value):
    """
    Return the integer with the named bits set, typed to match a value.

    Parameters
    ----------
    bitmask : type
        The :class:`BitMask` subclass.
    names : iterable
        Bit names.
    value : int, :class:`numpy.integer`, :class:`numpy.ndarray`
        The value the bits will be combined with.

    Returns
    -------
    int, :class:`numpy.integer`
        The combined bits, typed as by :func:`_bit_value`.
    """
    out = value.dtype.type(0) if isinstance(value, (np.ndarray, np.integer)) else 0
    for name in names:
        out = out | _bit_value(bitmask, name, value)
    return out


def _mask_operands(ufunc, inputs):
    """
    Check that the operands of a ufunc are masks of one class.

    Parameters
    ----------
    ufunc : :class:`numpy.ufunc`
        The ufunc, named in the error messages.
    inputs : tuple
        Its operands.

    Returns
    -------
    tuple
        The operands, all instances of the same :class:`BitMask` subclass.

    Raises
    ------
    BitMaskError
        Raised if an operand is not a mask, or the masks are of different
        classes.
    """
    cls = next(type(x) for x in inputs if isinstance(x, BitMask))
    for x in inputs:
        if not isinstance(x, BitMask):
            raise BitMaskError(
                f"{ufunc.__name__} with {cls.__name__} masks takes only other "
                f"{cls.__name__} masks, not {_describe_operand(x)}.  Use "
                "mask.flagged() for the flagged elements as booleans, or wrap integer "
                f"values as {cls.__name__}(values)."
            )
        _require_same_class(cls, x)
    return inputs


def _bit_operation(ufunc, method, inputs, kwargs):
    """
    Apply a bit operator (``|``, ``&``, ``^`` or ``~``) to masks.

    The operands must be masks of one class, and the result is a mask of that
    class, of their common integer type.  ``~`` toggles the declared bits that
    are not retired, and leaves undeclared and retired bits as they are.

    Besides a plain call, the binary operators support ``reduce``,
    ``accumulate`` and ``outer``: for example,
    ``np.bitwise_or.reduce(mask, axis=0)`` combines the bits along an axis.
    A result that is an array is a mask; a reduction to a single value is a
    plain integer, as indexing one element is.  ``at`` is refused, since its
    values are raw integers, and so is ``initial=``, which is a raw value.

    Parameters
    ----------
    ufunc : :class:`numpy.ufunc`
        :data:`numpy.bitwise_or`, :data:`numpy.bitwise_and`,
        :data:`numpy.bitwise_xor` or :data:`numpy.invert`.
    method : str
        The ufunc method: ``"__call__"``, ``"reduce"``, ``"accumulate"`` or
        ``"outer"``.
    inputs : tuple
        The operands.
    kwargs : dict
        The ufunc's keyword arguments.  ``out`` may name one mask of the same
        class, which receives the result.  ``dtype``, if given, must hold
        every bit of the operands.

    Returns
    -------
    BitMask, :class:`numpy.integer`
        The result, or the ``out`` mask if one was given.

    Raises
    ------
    BitMaskError
        Raised if an operand or ``out`` is not a mask of the same class, the
        operands have no common integer type, ``dtype`` or ``out`` cannot
        hold the result, or the method is ``at`` or given ``initial``.
    """
    if method == "at":
        raise BitMaskError(
            f"{ufunc.__name__}.at is not defined for a mask, since its values are raw "
            "integers.  Use mask.turn_on(flag, select=...) and the other writing "
            "methods, or operate on mask.array."
        )
    masks = _mask_operands(ufunc, inputs)
    cls = type(masks[0])
    if "initial" in kwargs:
        raise BitMaskError(
            f"initial= is a raw value, so {ufunc.__name__}.{method} on a mask does not "
            "take it."
        )
    arrays = [mask._require_array() for mask in masks]
    result_type = np.result_type(*arrays)
    if result_type.kind not in "iu":
        raise BitMaskError(
            "The arrays of these masks have no common integer type: "
            f"{', '.join(str(a.dtype) for a in arrays)}."
        )
    if kwargs.get("dtype") is not None:
        dtype = np.dtype(kwargs["dtype"])
        if dtype.kind not in "iu" or not np.can_cast(
            result_type, dtype, casting="safe"
        ):
            raise BitMaskError(
                f"A {cls.__name__} of {result_type} cannot be combined as {dtype} "
                "without losing bits."
            )
        result_type = dtype
    if ufunc is np.invert and method == "__call__":
        operation = np.bitwise_xor
        operands = (arrays[0], _combined_value(cls, cls.keys(), arrays[0]))
    else:
        # np.invert has no other methods; numpy raises for them itself.
        operation = getattr(ufunc, method)
        operands = arrays
    kwargs = dict(kwargs)
    out = kwargs.pop("out", ())
    if len(out) == 0:
        result = operation(*operands, **kwargs)
        return cls._wrap(result) if isinstance(result, np.ndarray) else result
    if len(out) != 1 or type(out[0]) is not cls:
        raise BitMaskError(
            f"The result of {ufunc.__name__} on {cls.__name__} masks can only be "
            f"written into a {cls.__name__}."
        )
    target = out[0]._require_array()
    if not np.can_cast(result_type, target.dtype, casting="safe"):
        raise BitMaskError(
            f"Writing {result_type} bits into a {target.dtype} mask could lose bits."
        )
    operation(*operands, out=target, **kwargs)
    return out[0]


class _SharedMethod:
    """
    A method of :class:`BitMask` with a class form and an instance form.

    The method is written once, as its class form, which takes raw values as
    its first argument after the class and has the one docstring describing
    both forms.  Called on the class, it is that function, bound to the class.
    Called on an instance, it is the instance form, a function built from the
    class form by :func:`_reads_array`, :func:`_changes_array` or
    :func:`_reads_element`, which applies it to the instance's array.

    Parameters
    ----------
    function : callable
        The class form.
    instance_form : callable
        The instance form, taking the instance first.
    """

    def __init__(self, function, instance_form):
        functools.update_wrapper(self, function)
        self._function = function
        self._instance_form = instance_form

    def __get__(self, instance, owner=None):
        if instance is None:
            return types.MethodType(self._function, owner)
        return types.MethodType(self._instance_form, instance)


def _instance_signature(function, parameters):
    """
    Return the signature of an instance form, for :func:`inspect.signature`.

    Parameters
    ----------
    function : callable
        The class form, whose first two parameters are the class and the raw
        values.
    parameters : list, None
        The instance form's parameters after ``self``.  If None, those of the
        class form after the raw values.

    Returns
    -------
    :class:`inspect.Signature`
        The signature, starting with ``self``.
    """
    signature = inspect.signature(function)
    if parameters is None:
        parameters = list(signature.parameters.values())[2:]
    self_parameter = inspect.Parameter("self", inspect.Parameter.POSITIONAL_OR_KEYWORD)
    return signature.replace(parameters=[self_parameter, *parameters])


def _reads_array(function):
    """
    Make a shared method whose instance form reads the instance's array.

    ``mask.method(*args)`` returns ``Cls.method(mask.array, *args)``.

    Parameters
    ----------
    function : callable
        The class form.

    Returns
    -------
    :class:`_SharedMethod`
        The shared method.
    """

    @functools.wraps(function)
    def instance_form(self, *args, **kwargs):
        return function(type(self), self._require_array(), *args, **kwargs)

    instance_form.__signature__ = _instance_signature(function, None)
    return _SharedMethod(function, instance_form)


def _changes_array(function):
    """
    Make a shared method whose instance form changes the instance's array.

    ``mask.method(*args, select=None)`` replaces the selected values of
    ``mask.array`` with ``Cls.method(values, *args)`` and returns None.

    Parameters
    ----------
    function : callable
        The class form, which returns new values.

    Returns
    -------
    :class:`_SharedMethod`
        The shared method.
    """
    parameters = list(inspect.signature(function).parameters.values())[2:]
    listed = " and ".join(parameter.name for parameter in parameters)

    @functools.wraps(function)
    def instance_form(self, *args, select=None, **kwargs):
        if len(args) > len(parameters):
            raise TypeError(
                f"mask.{function.__name__}() takes only {listed} by position; give "
                "select by keyword."
            )
        array = self._require_array()
        # NOTE: None cannot be passed through as the index: numpy reads it as
        # np.newaxis and would add an axis rather than select everything.
        _select = Ellipsis if select is None else select
        array[_select] = function(type(self), array[_select], *args, **kwargs)

    select = inspect.Parameter("select", inspect.Parameter.KEYWORD_ONLY, default=None)
    instance_form.__signature__ = _instance_signature(function, [*parameters, select])
    return _SharedMethod(function, instance_form)


def _reads_element(function):
    """
    Make a shared method whose instance form reads one element of the
    instance's array.

    ``mask.method(index)`` returns ``Cls.method(mask.array[index])``.

    Parameters
    ----------
    function : callable
        The class form, which takes a single value.

    Returns
    -------
    :class:`_SharedMethod`
        The shared method.
    """

    @functools.wraps(function)
    def instance_form(self, index):
        return function(type(self), self._require_array()[index])

    index = inspect.Parameter("index", inspect.Parameter.POSITIONAL_OR_KEYWORD)
    instance_form.__signature__ = _instance_signature(function, [index])
    return _SharedMethod(function, instance_form)


class BitMaskMeta(type):
    """
    The metaclass of :class:`BitMask`.

    It fixes the definition.  After a class is created, its ``bits``, its
    ``prefix`` and its bit attributes (``ImageBitMask.SATURATED``), including
    those inherited, cannot be reassigned or deleted, since that would bypass
    the checks made when the class was declared.  Declare a new subclass
    instead.

    A mask class that needs another metaclass as well has to use one derived
    from both.
    """

    def __setattr__(cls, name, value):
        if name in ("bits", "prefix") or _is_bit_attribute(cls, name):
            raise AttributeError(
                f"{cls.__name__}.{name} cannot be reassigned: a bit definition is "
                "fixed when its class is declared.  Declare a new subclass instead."
            )
        super().__setattr__(name, value)

    def __delattr__(cls, name):
        if name in ("bits", "prefix") or _is_bit_attribute(cls, name):
            raise AttributeError(
                f"{cls.__name__}.{name} cannot be deleted: a bit definition is fixed "
                "when its class is declared."
            )
        super().__delattr__(name)


class BitMask(NDArrayOperatorsMixin, metaclass=BitMaskMeta):
    """
    Named bit flags for an integer mask.

    A subclass declares the meaning of each bit (see the module
    documentation).  The class then interprets raw integer arrays, and an
    instance holds one integer array, as its interpreter's data.

    Parameters
    ----------
    array : array-like, optional
        The integer values, which are wrapped, not copied.  Anything
        :func:`numpy.asarray` turns into an integer array is accepted, and so
        is an instance of the same class, whose array is shared.
    shape : int, tuple, optional
        The shape of a new, zeroed array of :func:`minimum_dtype`.  Not with
        ``array``.
    signed : bool, optional
        With ``shape``, make the array of a signed type.  Unsigned by
        default.

    Raises
    ------
    BitMaskError
        Raised if ``array`` is not integers or is an instance of another
        class, or ``array`` is given with ``shape`` or ``signed``.

    Notes
    -----
    With neither ``array`` nor ``shape``, the instance has no array yet:
    ``mask.array`` is None, and every operation on the data raises
    :class:`BitMaskError` until one is given, by setting ``mask.array``.

    How an instance behaves as data:

    - The bit operators ``|``, ``&``, ``^`` and ``~`` (and
      :data:`numpy.bitwise_or`, :data:`numpy.bitwise_and`,
      :data:`numpy.bitwise_xor` and :data:`numpy.invert`) return an instance
      of the same class, of the operands' common integer type.  ``~`` toggles
      only the declared bits that are not retired.  The in-place forms write
      into the existing array, and refuse an operand of a wider type.
      ``reduce``, ``accumulate`` and ``outer`` work too, so that
      ``np.bitwise_or.reduce(mask, axis=0)`` combines bits along an axis;
      ``at`` is refused, since its values are raw integers.
    - ``==`` and ``!=`` compare the values element by element and return a
      boolean array; :func:`identical` compares whole masks.
    - The operators and ``==`` refuse an instance of another class, a
      boolean array and raw integers, with :class:`BitMaskError`.  Use
      ``mask.flagged()`` for booleans, or wrap integers as ``Cls(values)``.
    - Every other :mod:`numpy` function or ufunc treats an instance as its
      integer array, and returns plain arrays.
    - There is no conversion without a type, so ``np.asarray(mask)`` and
      ``data[mask]`` raise :class:`BitMaskError`.  With ``dtype=bool``, as
      :func:`numpy.ma.array` asks, the result is True wherever any bit is set;
      with an integer type, the values, refusing a cast that could lose bits.
    - Indexing with a slice or an index array returns an instance wrapping
      the selected values, and indexing a single element returns its integer
      value.  ``dtype``, ``any()``, ``all()``, ``sum()``, :class:`bool` and
      iteration also follow the integer array.
    - There is no ``astype``, since it would be ambiguous: use
      ``mask.flagged().astype(...)`` or ``mask.array.astype(...)``.
    """

    prefix: ClassVar[str] = "BIT"
    """
    Prefix used for the FITS header keywords recording the bit definitions.

    At most 6 characters, each an upper-case letter, digit, hyphen or
    underscore.  Bit ``n`` is recorded as ``{prefix}{n:02d}`` and the
    fingerprint as ``{prefix}H``.
    """

    bits: ClassVar[Mapping] = types.MappingProxyType({})
    """
    Mapping of bit name to :class:`BitDef`, in position order.

    A subclass declares it as a list of :class:`BitDef` objects, which becomes
    this read-only mapping when the class is created.  A subclass that
    doesn't declare it keeps its base's bits.
    """

    nbits: ClassVar[int] = 0
    """
    Number of declared bits, including any retired ones.
    """

    max_value: ClassVar[int] = 0
    """
    The value with every declared bit set, retired ones included.
    """

    # NOTE: This class and its metaclass build selectors with the public
    # BitSelector constructor, evaluate them with selector._matches(values),
    # and read the names of a plain set with selector._bit_names().  They use
    # no other part of BitSelector.  Argument handling and bit values shared
    # with BitSelector are module-level helpers (_flatten_terms, _names,
    # _bit_value, _combined_value, _bit_list).

    def __init_subclass__(cls, **kwargs):
        """
        Check a subclass's bit declaration and generate its bit attributes.

        Checking when the class is defined means an invalid declaration fails
        at import, before any mask is built from it.

        Raises
        ------
        BitMaskCodingError
            Raised if ``bits`` is not a list of :class:`BitDef` objects, if two
            bits share a name or a position, if a bit name is invalid, or if
            the header keyword ``prefix`` is invalid.
        """
        super().__init_subclass__(**kwargs)
        problem = _prefix_problem(cls.prefix)
        if problem is not None:
            raise BitMaskCodingError(f"{cls.__name__}: {problem}")

        if "bits" in cls.__dict__:
            declared = cls.__dict__["bits"]
            if not isinstance(declared, (list, tuple)) or not all(
                isinstance(bit, BitDef) for bit in declared
            ):
                raise BitMaskCodingError(
                    f"{cls.__name__}.bits must be a list of BitDef objects, such as "
                    "[BitDef('NODATA', 0, 'Pixel has no data'), ...]."
                )
        else:
            # A subclass that only adds methods keeps its base's bits.
            declared = list(cls.bits.values())

        reserved = {name for name in dir(BitMask) if not name.startswith("_")}
        names = [bit.name for bit in declared]
        positions = [bit.position for bit in declared]
        for name in names:
            problem = _name_problem(name, reserved)
            if problem is None and name in cls.__dict__:
                problem = f"the bit name {name!r} is also defined in the class body"
            if problem is not None:
                raise BitMaskCodingError(f"{cls.__name__}: {problem}.")
        repeated = sorted({name for name in names if names.count(name) > 1})
        if len(repeated) > 0:
            raise BitMaskCodingError(
                f"{cls.__name__}: more than one bit is named {repeated}."
            )
        shared = sorted({p for p in positions if positions.count(p) > 1})
        if len(shared) > 0:
            raise BitMaskCodingError(
                f"{cls.__name__}: more than one bit is declared at position {shared}."
            )

        # The definition is locked by the metaclass, so it is set here
        # through type itself.
        ordered = sorted(declared, key=lambda bit: bit.position)
        type.__setattr__(
            cls, "bits", types.MappingProxyType({bit.name: bit for bit in ordered})
        )
        for bit in ordered:
            type.__setattr__(cls, bit.name, _BitAttribute(bit.name, bit.description))
        cls.nbits = len(ordered)
        cls.max_value = sum(1 << position for position in positions)

    def __init__(self, array=None, *, shape=None, signed=None):
        if array is not None and shape is not None:
            raise BitMaskError("Give either array or shape, not both.")
        if array is not None and signed is not None:
            raise BitMaskError(
                "signed applies only to a new array made with shape; an array keeps "
                "its type."
            )
        self._array = None
        if array is not None:
            self._set_array(array, stacklevel=4)
        elif shape is not None:
            _signed = False if signed is None else signed
            self._array = np.zeros(
                shape, dtype=type(self).minimum_dtype(signed=_signed)
            )

    # ------------------------------------------------------------------
    # The definition
    # ------------------------------------------------------------------
    @classmethod
    def is_retired(cls, flag):
        """
        Determine whether a declared bit has been retired.

        Parameters
        ----------
        flag : str
            The bit name.

        Returns
        -------
        bool
            True if the bit is declared with ``retired=True``.

        Raises
        ------
        BitMaskError
            Raised if the flag is not declared.
        """
        return cls._declared_bit(flag).retired

    @classmethod
    def bit(cls, flag):
        """
        Return the position of a named bit.

        This reports the position of *any* declared bit, retired or not, since
        the position is a fact about the layout.  Whether a bit may be *set*
        is checked where it is set; see :func:`keys`.

        Parameters
        ----------
        flag : str
            The bit name.

        Returns
        -------
        int
            The bit position.

        Raises
        ------
        BitMaskError
            Raised if the flag is not declared.
        """
        return cls._declared_bit(flag).position

    @classmethod
    def _declared_bit(cls, flag):
        """
        Return the declaration of a named bit.

        Parameters
        ----------
        flag : str
            The bit name.

        Returns
        -------
        :class:`BitDef`
            The bit's declaration.

        Raises
        ------
        BitMaskError
            Raised if the flag is not declared.
        """
        if flag not in cls.bits:
            raise BitMaskError(
                f"{flag} is not a bit of {cls.__name__}.  Valid bits are: "
                f"{_bit_list(cls)}."
            )
        return cls.bits[flag]

    @classmethod
    def keys(cls):
        """
        Return the list of bit names that can be set, in bit order.

        Returns
        -------
        list
            Bit names, excluding any that have been retired.  Use
            :func:`all_keys` for the full layout, including retired bits.
        """
        return [key for key in cls.bits if not cls.is_retired(key)]

    @classmethod
    def all_keys(cls):
        """
        Return every declared bit name, in bit order, including retired ones.

        This is the layout that gets recorded in a file, so that a mask
        written before a bit was retired can still be interpreted.

        Returns
        -------
        list
            Every declared bit name.
        """
        return list(cls.bits.keys())

    @classmethod
    def minimum_dtype(cls, signed=False):
        """
        Return the smallest integer type that can hold every declared bit.

        What matters is the highest position: a class with bits at positions
        0 and 12 needs 13 bits.

        Parameters
        ----------
        signed : bool, optional
            Return a signed type.  Unsigned types are returned by default.

        Returns
        -------
        type
            The :mod:`numpy` integer type.

        Notes
        -----
        An unsigned type of ``n`` bits holds ``n`` bits, so 8 fit in
        ``uint8``.  A signed type keeps its sign bit free, except at 64 bits
        where there is no wider type, so ``int8`` holds up to 7 bits, ``int16``
        up to 15 and ``int32`` up to 31.  With 32 to 64 bits it is ``int64``,
        and bit 63, if declared, is the sign bit.

        :mod:`astropy.io.fits` writes and reads every one of these types.  The
        unsigned types wider than 8 bits are stored using the FITS ``BZERO``
        convention, which astropy reads back unchanged by default, but which
        a reader that ignores the convention sees as floating-point values.
        """
        candidates = (
            (np.int8, np.int16, np.int32, np.int64)
            if signed
            else (np.uint8, np.uint16, np.uint32, np.uint64)
        )
        for dtype in candidates:
            capacity = np.iinfo(dtype).bits - (1 if signed else 0)
            if cls.max_value.bit_length() <= capacity:
                return dtype
        return candidates[-1]

    # ------------------------------------------------------------------
    # Selections
    # ------------------------------------------------------------------
    @classmethod
    def any_of(cls, *bits):
        """
        Return a selector testing whether any of the given terms is true.

        This is ``|`` in a selection string (see :func:`parse`).

        Parameters
        ----------
        *bits : str, :class:`BitSelector`, iterable
            The terms: bit names, selectors, or iterables of either, which are
            flattened.  A selector is one term, so
            ``any_of(B.all_of("A", "B"), "C")`` is ``(A & B) | C``.  With no
            terms, every declared bit, retired ones included, as
            :func:`flagged` tests with no ``flag``.

        Returns
        -------
        :class:`BitSelector`
            The selector, which :func:`BitSelector.without` and
            :func:`BitSelector.none_of` refine.

        Raises
        ------
        BitMaskError
            Raised if a name is not a bit of this class, or the class declares
            no bits.
        """
        return BitSelector(cls, any_of=cls.all_keys() if len(bits) == 0 else bits)

    @classmethod
    def all_of(cls, *bits):
        """
        Return a selector testing whether all of the given terms are true.

        This is ``&`` in a selection string (see :func:`parse`).

        Parameters
        ----------
        *bits : str, :class:`BitSelector`, iterable
            The terms, at least two different ones, in the forms
            :func:`any_of` takes.  ``all_of("SATURATED", "COSMICRAY")`` selects
            elements with both bits set.

        Returns
        -------
        :class:`BitSelector`
            The selector.

        Raises
        ------
        BitMaskError
            Raised if a name is not a bit of this class, or there are fewer
            than two different terms: ``all_of(B.SATURATED | B.COSMICRAY)``
            has only one, which would select elements with either bit.
        """
        return BitSelector(cls, all_of=bits)

    @classmethod
    def odd_of(cls, *bits):
        """
        Return a selector testing whether an odd number of the given terms is
        true.

        This is ``^`` in a selection string (see :func:`parse`).  For two
        terms, it selects elements where exactly one is true; for three, where
        one or all three are, as the bitwise ``^`` does.

        Parameters
        ----------
        *bits : str, :class:`BitSelector`, iterable
            The terms, at least two, none repeated (repeats would cancel), in
            the forms :func:`any_of` takes.

        Returns
        -------
        :class:`BitSelector`
            The selector.

        Raises
        ------
        BitMaskError
            Raised if a name is not a bit of this class, a term is repeated,
            or there are fewer than two terms.
        """
        return BitSelector(cls, odd_of=bits)

    @classmethod
    def from_value(cls, value):
        """
        Return a selector for the bits set in a raw integer value.

        This is the one way in for a selection given as an integer, such as
        one stored by older code.

        Parameters
        ----------
        value : int
            The value.  A negative value of a signed :mod:`numpy` integer type
            is read as its bits, so the sign bit is bit 63 of an ``int64``.

        Returns
        -------
        :class:`BitSelector`
            A selector testing whether any of those bits is set.

        Raises
        ------
        BitMaskError
            Raised if ``value`` is not an integer, is zero (no bits, so it
            would select nothing), is a negative Python ``int``, or has bits
            set that this class does not declare.
        """
        _require_single_integer(value)
        _value = int(value)
        if _value < 0 and isinstance(value, np.signedinteger):
            _value += 1 << np.iinfo(value.dtype).bits
        if _value < 0:
            raise BitMaskError(f"{value} is negative, so it is not a set of bits.")
        if _value == 0:
            raise BitMaskError("0 has no bits set, so it would select nothing.")
        stray = _value & ~cls.max_value
        undeclared = [n for n in range(stray.bit_length()) if stray >> n & 1]
        if len(undeclared) > 0:
            raise BitMaskError(
                f"{value} has bits set that {cls.__name__} does not declare: "
                f"{undeclared}."
            )
        return cls.any_of([key for key in cls.all_keys() if _value >> cls.bit(key) & 1])

    @classmethod
    def parse(cls, spec):
        """
        Return the selector described by a selection string.

        A selection string is a logical expression over the bits of an
        element, written with bit names:

        ==========  ==============================================  ============
        Syntax      Selects elements where                          Method
        ==========  ==============================================  ============
        ``A``       bit ``A`` is set                                ``B.A``
        ``*``       any declared bit is set, retired ones included  ``any_of()``
        ``A | B``   at least one term is true                       ``any_of``
        ``A & B``   every term is true                              ``all_of``
        ``A ^ B``   an odd number of terms is true                  ``odd_of``
        ``A &! B``  the first term is true and no other is          ``none_of``
        ``S - T``   set ``S`` without the bits of ``T``             ``without``
        ==========  ==============================================  ============

        An operator may repeat (``A | B | C``), but two different operators
        cannot be mixed without parentheses: ``A | B & C`` is an error, and
        ``(A | B) & C`` is not.  ``-`` works on sets of bit names: ``*``, a
        name, or names joined by ``|``.  Names are case-sensitive; integers,
        ``~``, ``,`` and ``+`` are not accepted.  Spaces between tokens are
        ignored, and ``&!`` is a single token.

        :func:`flagged` and :func:`consolidate` accept a selection string as
        it is, so there is seldom a need to call this method directly.

        ``*``, ``&``, ``|`` and ``!`` are special in YAML and in shells, so
        quote a selection string wherever it is written.  ``str(selector)``
        gives a string that this method reads back into an equal selector.

        Parameters
        ----------
        spec : str
            The selection string, such as ``"(SATURATED | BPM) &! COSMICRAY"``.

        Returns
        -------
        :class:`BitSelector`
            The selector.

        Raises
        ------
        BitMaskError
            Raised if ``spec`` is not a string, is empty or malformed, names a
            bit this class does not declare, or describes a selection that is
            refused, for example one that provably selects nothing.
        """
        if not isinstance(spec, str):
            raise BitMaskError(
                "A selection must be given as a string, not "
                f"{type(spec).__name__}.  Use {cls.__name__}.from_value() for an "
                "integer."
            )
        if spec.strip() == "":
            raise BitMaskError(
                "A selection string must name at least one bit.  If it came from a "
                "configuration file or a shell, check that it was quoted."
            )
        tokens = re.findall(r"&!|\w+|\S", spec)
        try:
            selection, position = _parse_expression(cls, tokens, 0)
            if position < len(tokens):
                raise BitMaskError("a ')' has no matching '('.")
            if isinstance(selection, str):
                selection = cls.any_of(selection)
        except BitMaskError as error:
            raise BitMaskError(f"Cannot parse {spec!r}: {error}") from None
        return selection

    @classmethod
    def _selector(cls, flag):
        """
        Normalize a ``flag`` argument to a selector of this class.

        Parameters
        ----------
        flag : str, list, :class:`BitSelector`, None
            The bits.  A selection string is read by :func:`parse`.  If None,
            every declared bit, retired ones included.

        Returns
        -------
        :class:`BitSelector`
            The selector.
        """
        if flag is None:
            return cls.any_of()
        if isinstance(flag, BitSelector):
            _require_same_class(cls, flag)
            return flag
        if isinstance(flag, str) and _is_selection_string(flag):
            return cls.parse(flag)
        return BitSelector(cls, any_of=flag)

    @classmethod
    def _refuse_selection_string(cls, flag):
        """
        Refuse a selection string where bits must be named.

        A selection string says which elements to test, so it is accepted by
        :func:`flagged` and as the selection given to :func:`consolidate`.
        The methods that change or unpack bits take a bit name or a list of
        names instead.

        Parameters
        ----------
        flag : object
            The ``flag`` argument.  Anything but a selection string passes.

        Raises
        ------
        BitMaskError
            Raised if ``flag`` is a selection string.
        """
        if not isinstance(flag, str) or not _is_selection_string(flag):
            return
        names = re.findall(r"\w+", flag)
        example = f"{cls.__name__}.keys()" if len(names) == 0 else repr(names)
        raise BitMaskError(
            f"{flag!r} is a selection string, which says which elements to test.  "
            "Give the bits to change or unpack as a bit name or a list of names, "
            f"such as {example}."
        )

    @classmethod
    def _set_of_names(cls, flag, allow_retired):
        """
        Normalize a ``flag`` argument naming bits to set, clear or invert.

        Parameters
        ----------
        flag : str, list, :class:`BitSelector`
            The bits.
        allow_retired : bool
            Whether retired bits may be named, which is so only for clearing.

        Returns
        -------
        tuple
            The bit names, in bit order.

        Raises
        ------
        BitMaskError
            Raised if ``flag`` is None, is a selection string, is not a plain
            set of names, or names a retired bit that is not allowed.
        """
        if flag is None:
            raise BitMaskError("Name the bits to change.")
        cls._refuse_selection_string(flag)
        selector = cls._selector(flag)
        names = selector._bit_names()
        if names is None:
            raise BitMaskError(
                f"{selector} is not a set of bit names: it says which elements to "
                "test, not which bits to change."
            )
        if not allow_retired:
            retired = [name for name in names if cls.is_retired(name)]
            if len(retired) > 0:
                raise BitMaskError(
                    f"Retired bits of {cls.__name__} cannot be set: {retired}.  They "
                    "are kept only so that the remaining bits do not change position, "
                    "and so that masks written before they were retired can still be "
                    "read."
                )
        return names

    # ------------------------------------------------------------------
    # Values
    # ------------------------------------------------------------------
    @classmethod
    def _values(cls, array):
        """
        Normalize raw mask values given to a class method.

        Parameters
        ----------
        array : int, array-like, :class:`BitMask`
            The values.  An instance of this class gives its array.

        Returns
        -------
        int, :class:`numpy.integer`, :class:`numpy.ndarray`
            A Python or :mod:`numpy` integer, or an integer array.

        Raises
        ------
        BitMaskError
            Raised if the values are not integers, or are an instance of
            another class.
        """
        if isinstance(array, (bool, np.bool_)):
            raise BitMaskError("Mask values must be integers, not booleans.")
        if isinstance(array, (int, np.integer)):
            return array
        if isinstance(array, BitMask):
            _require_same_class(cls, array)
            return array._require_array()
        values = array if isinstance(array, np.ndarray) else np.asarray(array)
        _require_integer_type(values)
        return values

    @classmethod
    def _declared_value(cls, value):
        """
        Return the integer with every declared bit set that fits in a value.

        Parameters
        ----------
        value : int, :class:`numpy.integer`, :class:`numpy.ndarray`
            The value the bits will be combined with.

        Returns
        -------
        int, :class:`numpy.integer`
            The declared bits, retired ones included, typed as by
            :func:`_bit_value`.  A declared bit too wide for a :mod:`numpy`
            value's type is left out, since it cannot be set there.
        """
        if not isinstance(value, (np.ndarray, np.integer)):
            return cls.max_value
        width = np.iinfo(value.dtype).bits
        return _combined_value(
            cls, [key for key in cls.all_keys() if cls.bit(key) < width], value
        )

    @classmethod
    def _check_undeclared(cls, values, stacklevel):
        """
        Warn if integer values have bits set that this class does not declare.

        Parameters
        ----------
        values : :class:`numpy.ndarray`
            The values.
        stacklevel : int
            The ``stacklevel`` of the warning, so that it points to the
            caller's code.

        Warns
        -----
        BitMaskWarning
            Issued if any value has an undeclared bit set, saying how many
            elements and which bits.
        """
        # NOTE: One pass, with no temporary array, settles the usual case of
        # no undeclared bits; counting the elements needs a second.
        stray = np.bitwise_or.reduce(values, axis=None) & ~cls._declared_value(values)
        if stray == 0:
            return
        width = np.iinfo(values.dtype).bits
        bits = int(stray) & ((1 << width) - 1)
        positions = [n for n in range(width) if bits >> n & 1]
        count = int(np.count_nonzero(cls.undeclared(values)))
        warnings.warn(
            f"{count} of {values.size} values have bits set that {cls.__name__} does "
            f"not declare: {positions}.  flagged() and the other methods ignore them; "
            "undeclared() finds them.",
            BitMaskWarning,
            stacklevel=stacklevel,
        )

    @classmethod
    def _wrap(cls, array):
        """
        Return an instance holding an array, without checking it.

        This is for results computed from masks that were checked already,
        such as slices and the results of the bit operators.

        Parameters
        ----------
        array : :class:`numpy.ndarray`
            The integer values.

        Returns
        -------
        BitMask
            The instance.
        """
        mask = cls.__new__(cls)
        mask._array = array
        return mask

    # ------------------------------------------------------------------
    # The shared methods.  Each is written once, as its class form, on raw
    # values; _SharedMethod builds the instance form, on the instance's
    # array, and the one docstring describes both.
    # ------------------------------------------------------------------
    @_reads_array
    def flagged(cls, array, flag=None, invert=False):
        """
        Determine where a selection is met.

        Called on the class, ``ImageBitMask.flagged(array, flag=None,
        invert=False)`` tests the raw values given first.  Called on an
        instance, ``mask.flagged(flag=None, invert=False)`` tests the
        instance's array.

        Parameters
        ----------
        array : int, array-like
            Class form only: the mask value or values to test.  Anything
            :func:`numpy.asarray` turns into an integer array is accepted.
        flag : str, list, :class:`BitSelector`, optional
            The selection: a selection string, such as ``"SATURATED |
            COSMICRAY"``, in the syntax of :func:`parse`; a name or a list of
            names or selectors, any of which must be true; or a selector
            built from the class.  If None, every declared bit is
            tested, retired ones included, so the result reports whether a
            value is flagged at all.  Undeclared bits are never tested.
        invert : bool, optional
            Return where the selection is *not* met instead.

        Returns
        -------
        bool, :class:`numpy.bool`, :class:`numpy.ndarray`
            True where the selection is met (for a list of bits, where any of
            them is set), or the opposite with ``invert``.

        Raises
        ------
        BitMaskError
            Raised if a selection string cannot be parsed or provably selects
            nothing, a list of bits holds a selection string, a name is not a
            bit of this class, the values are not integers, a selected bit
            does not fit in their type, or an instance has no array.
        """
        values = cls._values(array)
        if flag is None and len(cls.all_keys()) == 0:
            if np.ndim(values) > 0:
                return np.full(np.shape(values), invert, dtype=bool)
            return invert
        out = cls._selector(flag)._matches(values)
        if not isinstance(out, np.ndarray):
            return out != invert
        if invert:
            np.logical_not(out, out=out)
        return out

    @_reads_element
    def flagged_bits(cls, value):
        """
        Return the names of the bits set in one mask value.

        Called on the class, ``ImageBitMask.flagged_bits(value)`` reports a
        single raw value.  Called on an instance, ``mask.flagged_bits(index)``
        reports the element of the instance's array at ``index``.

        Parameters
        ----------
        value : int
            Class form only: a single mask value.
        index : int, tuple
            Instance form only: the index of the element to report.

        Returns
        -------
        list
            The names of the declared bits that are set, in bit order,
            retired ones included.

        Raises
        ------
        BitMaskError
            Raised if the value is not a single integer, a declared bit does
            not fit in its type, or an instance has no array.
        """
        _require_single_integer(value)
        # NOTE: Only zero has no bits set.  A negative value is not empty: in a
        # signed mask, it is one with the sign bit set.
        if value == 0:
            return []
        return [
            key for key in cls.all_keys() if (value & _bit_value(cls, key, value)) != 0
        ]

    @_changes_array
    def turn_on(cls, array, flag):
        """
        Set bits.

        Called on the class, ``ImageBitMask.turn_on(array, flag)`` returns new
        values and leaves ``array`` unchanged.  Called on an instance,
        ``mask.turn_on(flag, select=None)`` changes the instance's array in
        place and returns None; ``mask.SATURATED[select] = True`` is a shorter
        way to set one bit.

        Parameters
        ----------
        array : int, array-like
            Class form only: the mask value or values.
        flag : str, list, :class:`BitSelector`
            The bits to set: a name or a list of names.  A selection string
            is refused, a selector must be a plain set of names, and a
            retired bit cannot be set.
        select : array-like, int, tuple, slice, optional
            Instance form only, by keyword: a boolean array or an index
            selecting where to set them.  If None, everywhere.

        Returns
        -------
        int, :class:`numpy.ndarray`, None
            The class form returns the new values, with the input type
            preserved; the instance form returns None.

        Raises
        ------
        BitMaskError
            Raised if ``flag`` is a selection string or a selector that is not
            a plain set of names, a bit is not a bit of this class, or is
            retired, or does not fit in the values' type, the values are not
            integers, or an instance has no array.
        """
        values = cls._values(array)
        names = cls._set_of_names(flag, allow_retired=False)
        return values | _combined_value(cls, names, values)

    @_changes_array
    def turn_off(cls, array, flag):
        """
        Clear bits.

        Called on the class, ``ImageBitMask.turn_off(array, flag)`` returns
        new values and leaves ``array`` unchanged.  Called on an instance,
        ``mask.turn_off(flag, select=None)`` changes the instance's array in
        place and returns None.

        Parameters
        ----------
        array : int, array-like
            Class form only: the mask value or values.
        flag : str, list, :class:`BitSelector`
            The bits to clear: a name or a list of names.  A selection
            string is refused, and a selector must be a plain set of names.
            Retired bits can be cleared.
        select : array-like, int, tuple, slice, optional
            Instance form only, by keyword: a boolean array or an index
            selecting where to clear them.  If None, everywhere.

        Returns
        -------
        int, :class:`numpy.ndarray`, None
            The class form returns the new values, with the input type
            preserved; the instance form returns None.

        Raises
        ------
        BitMaskError
            Raised if ``flag`` is a selection string or a selector that is not
            a plain set of names, a bit is not a bit of this class or does not
            fit in the values' type, the values are not integers, or an
            instance has no array.
        """
        values = cls._values(array)
        names = cls._set_of_names(flag, allow_retired=True)
        return values & ~_combined_value(cls, names, values)

    @_changes_array
    def toggle(cls, array, flag):
        """
        Invert bits.

        Called on the class, ``ImageBitMask.toggle(array, flag)`` returns new
        values and leaves ``array`` unchanged.  Called on an instance,
        ``mask.toggle(flag, select=None)`` changes the instance's array in
        place and returns None.

        Parameters
        ----------
        array : int, array-like
            Class form only: the mask value or values.
        flag : str, list, :class:`BitSelector`
            The bits to invert: a name or a list of names.  A selection
            string is refused, a selector must be a plain set of names, and
            a retired bit cannot be toggled, since that could set it.
        select : array-like, int, tuple, slice, optional
            Instance form only, by keyword: a boolean array or an index
            selecting where to invert them.  If None, everywhere.

        Returns
        -------
        int, :class:`numpy.ndarray`, None
            The class form returns the new values, with the input type
            preserved; the instance form returns None.

        Raises
        ------
        BitMaskError
            Raised if ``flag`` is a selection string or a selector that is not
            a plain set of names, a bit is not a bit of this class, or is
            retired, or does not fit in the values' type, the values are not
            integers, or an instance has no array.
        """
        values = cls._values(array)
        names = cls._set_of_names(flag, allow_retired=False)
        return values ^ _combined_value(cls, names, values)

    @_changes_array
    def consolidate(cls, array, flag, consolidated_flag):
        """
        Set one bit wherever a selection is met.

        Called on the class, ``ImageBitMask.consolidate(array, flag,
        consolidated_flag)`` returns new values and leaves ``array``
        unchanged.  Called on an instance, ``mask.consolidate(flag,
        consolidated_flag, select=None)`` changes the instance's array in
        place and returns None.

        Parameters
        ----------
        array : int, array-like
            Class form only: the mask value or values.
        flag : str, list, :class:`BitSelector`
            The selection, as for :func:`flagged`, so a selection string is
            accepted.
        consolidated_flag : str, list, :class:`BitSelector`
            The bit to set where the selection is met, as for
            :func:`turn_on`: a name, not a selection string.
        select : array-like, int, tuple, slice, optional
            Instance form only, by keyword: a boolean array or an index
            limiting where to look.  If None, everywhere.

        Returns
        -------
        int, :class:`numpy.ndarray`, None
            The class form returns the new values, with the input type
            preserved; the instance form returns None.

        Raises
        ------
        BitMaskError
            Raised as by :func:`flagged` and :func:`turn_on`.
        """
        values = cls._values(array)
        where = cls.flagged(values, flag=flag)
        turned_on = cls.turn_on(values, consolidated_flag)
        if isinstance(values, np.ndarray):
            return np.where(where, turned_on, values)
        return turned_on if where else values

    @_reads_array
    def unpack(cls, array, flag=None):
        """
        Return one boolean array per bit.

        Called on the class, ``ImageBitMask.unpack(array, flag=None)`` unpacks
        raw values.  Called on an instance, ``mask.unpack(flag=None)`` unpacks
        the instance's array.

        Parameters
        ----------
        array : int, array-like
            Class form only: the mask value or values.
        flag : str, list, :class:`BitSelector`, optional
            The bits to unpack: a name or a list of names.  A selection
            string is refused, and a selector must be a plain set of names.
            If None, every declared bit is unpacked, retired ones included.

        Returns
        -------
        tuple
            One boolean array per bit, in the order given (bit order for a
            selector or None).

        Raises
        ------
        BitMaskError
            Raised as by :func:`flagged`, or if ``flag`` is a selection string.
        """
        values = cls._values(array)
        cls._refuse_selection_string(flag)
        if flag is None:
            names = cls.all_keys()
        elif isinstance(flag, BitSelector):
            names = list(cls._set_of_names(flag, allow_retired=True))
        else:
            names = _names(cls, flag)
        return tuple(cls.flagged(values, flag=name) for name in names)

    @_reads_array
    def undeclared(cls, array):
        """
        Determine where bits are set that the class does not declare.

        These are bits at a reserved position or beyond the last declared
        bit.  :func:`flagged` and the other methods ignore them.  Called on
        the class, ``ImageBitMask.undeclared(array)`` checks raw values.
        Called on an instance, ``mask.undeclared()`` checks the instance's
        array; the same check is made, with a :class:`BitMaskWarning`, when
        the instance is given an array.

        Parameters
        ----------
        array : int, array-like
            Class form only: the mask value or values to check.

        Returns
        -------
        bool, :class:`numpy.bool`, :class:`numpy.ndarray`
            True where an undeclared bit is set.

        Raises
        ------
        BitMaskError
            Raised if the values are not integers, or an instance has no
            array.
        """
        values = cls._values(array)
        return _any_set(values, ~cls._declared_value(values))

    # ------------------------------------------------------------------
    # The instance's data
    # ------------------------------------------------------------------
    @property
    def array(self):
        """
        The integer values, or None if the instance has none yet.

        Setting it replaces the values, with the same checks as the
        constructor, including the warning for undeclared bits.  Values
        written into the array directly (``mask.array[...] = ...``) are not
        checked.
        """
        return self._array

    @array.setter
    def array(self, value):
        self._set_array(value, stacklevel=4)

    def _set_array(self, value, stacklevel):
        """
        Replace the instance's array, checking the new values.

        Parameters
        ----------
        value : array-like, BitMask, None
            The new values.  An instance of the same class shares its array,
            which is not checked again.
        stacklevel : int
            The ``stacklevel`` of a warning for undeclared bits.

        Raises
        ------
        BitMaskError
            Raised if the values are not integers, or are an instance of
            another class.

        Warns
        -----
        BitMaskWarning
            Issued if a value has a bit set that the class does not declare.
        """
        if value is None:
            self._array = None
            return
        if isinstance(value, BitMask):
            _require_same_class(type(self), value)
            self._array = value._require_array()
            return
        values = value if isinstance(value, np.ndarray) else np.asarray(value)
        _require_integer_type(values)
        type(self)._check_undeclared(values, stacklevel)
        self._array = values

    def _require_array(self):
        """
        Return the instance's array, which must exist.

        Returns
        -------
        :class:`numpy.ndarray`
            The values.

        Raises
        ------
        BitMaskError
            Raised if the instance has no array.
        """
        if self._array is None:
            raise BitMaskError(
                f"This {type(self).__name__} has no array yet.  Give one to the "
                f"constructor, {type(self).__name__}(array) or "
                f"{type(self).__name__}(shape=...), or set mask.array."
            )
        return self._array

    def _set_bit(self, name, item, value):
        """
        Set one bit where a boolean value is True, and clear it elsewhere.

        Parameters
        ----------
        name : str
            The bit name.
        item : index
            Where to apply the value.
        value : bool, array-like
            True to set the bit and False to clear it, as a scalar or an array
            that broadcasts to ``mask.array[item]``.

        Raises
        ------
        BitMaskError
            Raised if the value is not boolean, or would set a retired bit.
        """
        array = self._require_array()
        flags = np.asarray(value)
        if flags.dtype != bool:
            raise BitMaskError(
                "Assign True, False or a boolean array to a bit, not values of type "
                f"{flags.dtype}."
            )
        if type(self).is_retired(name) and flags.any():
            raise BitMaskError(f"{name} is retired, so it can be cleared but not set.")
        region = array[item]
        bit = _bit_value(type(self), name, array)
        array[item] = np.where(flags, region | bit, region & ~bit)

    @property
    def shape(self):
        """
        The shape of the array.
        """
        return self._require_array().shape

    @property
    def ndim(self):
        """
        The number of dimensions of the array.
        """
        return self._require_array().ndim

    @property
    def size(self):
        """
        The number of elements of the array.
        """
        return self._require_array().size

    @property
    def dtype(self):
        """
        The integer type of the array.
        """
        return self._require_array().dtype

    def __len__(self):
        return len(self._require_array())

    def __iter__(self):
        return (self[i] for i in range(len(self)))

    def __bool__(self):
        return bool(self._require_array())

    def __array__(self, dtype=None, copy=None):
        array = self._require_array()
        name = type(self).__name__
        if dtype is None:
            raise BitMaskError(
                f"This {name} has no conversion to an array without a type.  Use "
                "mask.array for the integer values, or mask.flagged() for the flagged "
                "elements as booleans."
            )
        _dtype = np.dtype(dtype)
        if _dtype == np.dtype(bool):
            if copy is False:
                raise ValueError(
                    "The booleans of a mask are computed, so they cannot be returned "
                    "without a copy."
                )
            return array != 0
        if _dtype.kind not in "iu":
            raise BitMaskError(
                f"A mask converts to booleans or to an integer type, not to {_dtype}."
            )
        if not np.can_cast(array.dtype, _dtype, casting="safe"):
            raise BitMaskError(
                f"Converting a {array.dtype} mask to {_dtype} could lose bits.  Use "
                "mask.array.astype() to convert it anyway."
            )
        return array.astype(_dtype, copy=copy is True)

    def __array_ufunc__(self, ufunc, method, *inputs, **kwargs):
        out = kwargs.get("out", ())
        if ufunc in (np.bitwise_or, np.bitwise_and, np.bitwise_xor, np.invert):
            return _bit_operation(ufunc, method, inputs, kwargs)
        if ufunc in (np.equal, np.not_equal):
            masks = _mask_operands(ufunc, inputs)
            if any(isinstance(x, (BitMask, BitPlane)) for x in out):
                raise BitMaskError(
                    f"The result of {ufunc.__name__} is boolean, which a mask cannot "
                    "hold."
                )
            return getattr(ufunc, method)(
                *(mask._require_array() for mask in masks), **kwargs
            )
        if any(isinstance(x, (BitMask, BitPlane)) for x in out):
            raise BitMaskError(
                "Only the bit operators (|, &, ^, ~) write into a mask, not "
                f"{ufunc.__name__}.  Operate on mask.array to change the values "
                "directly."
            )
        return getattr(ufunc, method)(*_plain_operands(inputs), **kwargs)

    def __array_function__(self, func, types, args, kwargs):
        return func(*_plain_operands(args), **_plain_operands(kwargs))

    def __getitem__(self, item):
        values = self._require_array()[item]
        if isinstance(values, np.ndarray):
            return type(self)._wrap(values)
        return values

    def __setitem__(self, item, value):
        array = self._require_array()
        if isinstance(value, BitMask):
            _require_same_class(type(self), value)
            array[item] = value._require_array()
            return
        values = np.asarray(value)
        if values.dtype == bool:
            raise BitMaskError(
                "A boolean value does not say which bit to set.  Set a bit by name, "
                "for example mask.SATURATED[region] = True."
            )
        _require_integer_type(values)
        type(self)._check_undeclared(values, stacklevel=3)
        array[item] = values

    def any(self, *args, **kwargs):
        """
        Test whether any value is non-zero, as :meth:`numpy.ndarray.any` does
        for ``mask.array``.  ``mask.flagged().any()`` tests only the declared
        bits.
        """
        return self._require_array().any(*args, **kwargs)

    def all(self, *args, **kwargs):
        """
        Test whether every value is non-zero, as :meth:`numpy.ndarray.all`
        does for ``mask.array``.  ``mask.flagged().all()`` tests only the
        declared bits.
        """
        return self._require_array().all(*args, **kwargs)

    def sum(self, *args, **kwargs):
        """
        Sum the integer values, as :meth:`numpy.ndarray.sum` does for
        ``mask.array``.  ``mask.flagged().sum()`` counts the flagged elements.
        """
        return self._require_array().sum(*args, **kwargs)

    def copy(self):
        """
        Return an instance of the same class with a copy of the array.
        """
        return type(self)._wrap(None if self._array is None else self._array.copy())

    def identical(self, other):
        """
        Determine whether another mask has the same class and values.

        Unlike ``==``, which compares the values element by element, this
        compares whole masks and returns a single answer.

        Parameters
        ----------
        other : object
            The object to compare.

        Returns
        -------
        bool
            True if ``other`` is an instance of the same class with equal
            values, or both have no array.
        """
        if type(other) is not type(self):
            return False
        if self._array is None or other._array is None:
            return self._array is None and other._array is None
        return bool(np.array_equal(self._array, other._array))

    def __repr__(self):
        name = type(self).__name__
        if self._array is None:
            return f"{name}(no array)"
        counts = [
            f"{key}: {np.count_nonzero(plane)}"
            for key, plane in zip(
                self.all_keys(), type(self).unpack(self._array, flag=self.all_keys())
            )
            if np.any(plane)
        ]
        summary = "none" if len(counts) == 0 else ", ".join(counts)
        return (
            f"{name}(shape={self._array.shape}, dtype={self._array.dtype}; "
            f"{np.count_nonzero(self.flagged())} of {self._array.size} flagged; "
            f"{summary})"
        )

    # ------------------------------------------------------------------
    # Output
    # ------------------------------------------------------------------
    @classmethod
    def info(cls, format="long"):
        """
        Describe the declared bits.

        Retired bits are included and marked, since their descriptions are
        what make an older mask interpretable.

        Parameters
        ----------
        format : {'long', 'table'}, optional
            ``'long'`` prints each bit's position, name and description.
            ``'table'`` returns them as a table instead, with the columns
            ``bit``, ``value``, ``name``, ``description`` and ``retired``,
            which can be written out, for example as reStructuredText with
            ``.write(..., format='ascii.rst')``.

        Returns
        -------
        None, :class:`astropy.table.Table`
            The table, for ``format='table'``.

        Raises
        ------
        BitMaskError
            Raised for an unknown ``format``.
        """
        if format == "table":
            keys = cls.all_keys()
            return Table(
                {
                    "bit": np.array([cls.bit(key) for key in keys], dtype=int),
                    "value": np.array(
                        [1 << cls.bit(key) for key in keys], dtype=np.uint64
                    ),
                    "name": np.array(keys, dtype=str),
                    "description": np.array(
                        [cls.bits[key].description for key in keys], dtype=str
                    ),
                    "retired": np.array(
                        [cls.bits[key].retired for key in keys], dtype=bool
                    ),
                }
            )
        if format != "long":
            raise BitMaskError(f"Unknown format {format!r}; use 'long' or 'table'.")
        for key in cls.all_keys():
            retired = " (retired)" if cls.bits[key].retired else ""
            print(f"         Bit: {key} = {cls.bit(key)}{retired}")
            print(textwrap.fill(f" Description: {cls.bits[key].description}", width=78))
            print(" ")

    @classmethod
    def _resolve_prefix(cls, prefix):
        """
        Return the header keyword prefix to use, checking an override.

        Parameters
        ----------
        prefix : str, None
            A prefix overriding :attr:`prefix`, or None to use the class's own.

        Returns
        -------
        str
            The prefix.

        Raises
        ------
        BitMaskError
            Raised if the override is not a valid prefix.
        """
        if prefix is None:
            return cls.prefix
        problem = _prefix_problem(prefix)
        if problem is not None:
            raise BitMaskError(problem)
        return prefix

    @classmethod
    def fingerprint(cls):
        """
        Return a short hash of the bit names and descriptions, in bit order.

        :func:`validate_header` compares names and positions, which catches
        any change of a bit's name or position, adding or removing a bit
        included.  It cannot catch a bit whose meaning changed while its name
        stayed the same; comparing this fingerprint can.

        Retiring a bit does not change the fingerprint, since retirement is
        exactly the change that files written beforehand must survive.
        Neither do the positions, which :func:`validate_header` checks.

        Returns
        -------
        str
            The first 16 hexadecimal digits of the SHA-256 hash of the
            definitions.
        """
        definitions = [[key, cls.bits[key].description] for key in cls.all_keys()]
        encoded = json.dumps(definitions, ensure_ascii=False).encode("utf-8")
        return hashlib.sha256(encoded).hexdigest()[:16]

    @classmethod
    def to_header(cls, hdr=None, prefix=None):
        """
        Record the bit definitions in a FITS header.

        Writing the definitions alongside the mask is what makes a stored mask
        interpretable later, and is what :func:`validate_header` checks
        against.  One card is written per bit, plus ``{prefix}H`` holding the
        :func:`fingerprint`.  Bit ``n`` is recorded as ``{prefix}{n:02d}``,
        with its name as the value and its description as the comment.  The
        number is always two digits, whatever the number of bits, so that a
        bit's keyword never changes as bits are added.  A reserved position
        has no card.

        Parameters
        ----------
        hdr : :class:`astropy.io.fits.Header`, optional
            Header to modify in place.  If None, a new header is created.
        prefix : str, optional
            Keyword prefix, overriding :attr:`prefix`.

        Returns
        -------
        :class:`astropy.io.fits.Header`
            The header including the bit definitions.

        Raises
        ------
        BitMaskError
            Raised if ``prefix`` is given and is not a valid prefix.

        Notes
        -----
        Retired bits are recorded, and the comment of a retired bit's card
        starts with ``[RETIRED]``.  What is recorded is the bit *layout*, and
        a mask written before a bit was retired still has that bit set;
        omitting it would make every such file fail :func:`validate_header`.
        """
        _prefix = cls._resolve_prefix(prefix)
        _hdr = fits.Header() if hdr is None else hdr
        for key in cls.all_keys():
            keyword = f"{_prefix}{cls.bit(key):02d}"
            # NOTE: The marker is for people reading the header; the
            # definition is in the class, which validate_header compares.
            description = cls.bits[key].description
            if cls.bits[key].retired:
                description = f"[RETIRED] {description}"
            _hdr[keyword] = (key, _fits_comment(keyword, key, description))
        _hdr[f"{_prefix}H"] = (cls.fingerprint(), "Fingerprint of the bit definitions")
        return _hdr

    @classmethod
    def parse_header(cls, hdr, prefix=None):
        """
        Read bit definitions from a FITS header.

        Any keyword made of the prefix and a bit number is read, so a file
        written with bit numbers of a different width (for example
        ``PIXBIT1`` rather than ``PIXBIT01``) is still understood.

        Parameters
        ----------
        hdr : :class:`astropy.io.fits.Header`
            The header to read.
        prefix : str, optional
            Keyword prefix, overriding :attr:`prefix`.

        Returns
        -------
        dict
            Mapping of bit position to bit name, as recorded in the header.

        Raises
        ------
        BitMaskError
            Raised if ``prefix`` is given and is not a valid prefix.
        """
        _prefix = cls._resolve_prefix(prefix)
        found = {}
        for keyword in hdr.keys():
            if not keyword.startswith(_prefix):
                continue
            suffix = keyword[len(_prefix) :]
            if not suffix.isdigit():
                continue
            found[int(suffix)] = hdr[keyword]
        return found

    @classmethod
    def validate_header(cls, hdr, prefix=None):
        """
        Check that a header's bit definitions match this class.

        A mask value only means anything with respect to the definitions in
        force when it was written.  If a bit's name or position has changed
        since, or a bit has been added or removed, a stored value could be
        silently reinterpreted, so any such difference, in either direction,
        is reported rather than tolerated.

        If the header also records a :func:`fingerprint` and it differs from
        this class's, a description changed while its name stayed the same.
        That is reported as a :class:`~astropy.nddata.BitMaskWarning`, not an error,
        since a reworded description usually leaves the meaning unchanged.  A
        header without a fingerprint is checked by names and positions only.

        Parameters
        ----------
        hdr : :class:`astropy.io.fits.Header`
            The header to check.
        prefix : str, optional
            Keyword prefix, overriding :attr:`prefix`.

        Raises
        ------
        BitMaskError
            Raised if ``prefix`` is given and is not a valid prefix, if the
            header records no bits for the prefix, or if it records bits that
            disagree with the class declaration.

        Warns
        -----
        BitMaskWarning
            Issued if the bit names match but the fingerprint does not.
        """
        _prefix = cls._resolve_prefix(prefix)
        found = cls.parse_header(hdr, prefix=_prefix)
        if len(found) == 0:
            raise BitMaskError(
                f"Header records no bit definitions with the prefix {_prefix}, so its "
                "mask values cannot be interpreted."
            )
        expected = {cls.bit(key): key for key in cls.all_keys()}
        if found != expected:
            differences = [
                f"bit {value}: file has {found.get(value, 'nothing')!r}, "
                f"{cls.__name__} has {expected.get(value, 'nothing')!r}"
                for value in sorted(set(found) | set(expected))
                if found.get(value) != expected.get(value)
            ]
            raise BitMaskError(
                f"Bit definitions in the file do not match {cls.__name__}: "
                + "; ".join(differences)
                + ".  Mask values written under different definitions mean different "
                "things."
            )
        keyword = f"{_prefix}H"
        if keyword in hdr and hdr[keyword] != cls.fingerprint():
            warnings.warn(
                f"The bit names in the file match {cls.__name__}, but its fingerprint "
                f"({keyword} = {hdr[keyword]!r}) does not match {cls.fingerprint()!r}: "
                "at least one bit description has changed since the file was "
                "written.  Check that each bit still means what it did.",
                BitMaskWarning,
                stacklevel=2,
            )

    # ------------------------------------------------------------------
    # Conversion to and from astropy's bit flag name maps
    # ------------------------------------------------------------------
    @classmethod
    def from_flag_name_map(cls, flag_name_map, *, name=None, prefix="BIT", module=None):
        """
        Create a mask class from an ``astropy`` bit flag name map.

        Each flag of the map, including those it inherits, becomes a bit: a
        flag with the value :math:`2^k` becomes a bit at position :math:`k`,
        with the flag's name in its original case.  A flag's comment, if it
        has one, becomes the bit's description; a flag without one gets an
        empty description.  The map's ``__version__`` has no counterpart and
        is dropped.

        The new class is a subclass of the class this is called on, so it can
        be called on a subclass of :class:`BitMask` that adds methods but
        declares no bits.

        Parameters
        ----------
        flag_name_map : type
            A subclass of the deprecated :class:`BitFlagNameMap`.
        name : str, optional
            The name of the new class.  By default, the name of the map.
        prefix : str, optional
            The header keyword prefix of the new class.
        module : str, optional
            The module the new class records as its own.  By default, this
            module.  A mask whose class is made here can be pickled only if
            ``pickle`` can find the class by name: pass ``module=__name__``
            and assign the class to a module-level variable with the same
            name as the class.

        Returns
        -------
        type
            The new subclass.

        Raises
        ------
        BitMaskError
            Raised if ``flag_name_map`` is not a :class:`BitFlagNameMap`
            subclass, or if one of its flags is beyond bit 63.
        BitMaskCodingError
            Raised if the flags cannot be declared as bits: for example, if a
            flag's name is the name of a :class:`BitMask` attribute, or if
            ``prefix`` is not a valid prefix.
        """
        if not isinstance(flag_name_map, type) or not issubclass(
            flag_name_map, BitFlagNameMap
        ):
            raise BitMaskError(
                f"{flag_name_map!r} is not a BitFlagNameMap subclass, so it cannot be "
                "converted to a BitMask."
            )
        # A map looks up its flags without regard to case, so the original
        # names are found in the class dictionaries, nearest class first.  The
        # map's own entries (_locked, __version__, _cache) begin with an
        # underscore, as does everything that is not a flag.
        flags = {}
        for base in flag_name_map.__mro__:
            for key, value in vars(base).items():
                if key.startswith("_") or not isinstance(value, BitFlag):
                    continue
                flags.setdefault(key, value)
        bits = []
        for key, value in flags.items():
            position = int(value).bit_length() - 1
            if position > 63:
                raise BitMaskError(
                    f"{flag_name_map.__name__}.{key} has the value 2**{position}, "
                    "beyond bit 63, the last a BitMask can declare."
                )
            description = vars(value).get("__doc__")
            bits.append(
                BitDef(key, position, "" if description is None else description)
            )
        namespace = {"bits": bits, "prefix": prefix}
        if module is not None:
            namespace["__module__"] = module
        return type(cls)(
            flag_name_map.__name__ if name is None else name, (cls,), namespace
        )

    @classmethod
    def to_flag_name_map(cls, *, name=None):
        """
        Create an ``astropy`` bit flag name map from this class.

        Each declared bit, retired or not, becomes a flag with the value
        :math:`2^k` for position :math:`k`, and its description becomes the
        flag's comment.  Retirement has no counterpart in a map and is
        dropped.  This lets code that still expects the deprecated interface
        (:class:`BitFlagNameMap`, through ``flag_name_map=``) be given a mask
        class's definitions.  Creating the map issues no deprecation warning.

        Parameters
        ----------
        name : str, optional
            The name of the map.  By default, the name of this class.

        Returns
        -------
        type
            The new subclass of :class:`BitFlagNameMap`.

        Raises
        ------
        BitMaskError
            Raised if two bit names differ only in case, which a map cannot
            tell apart.
        """
        lower = [key.lower() for key in cls.all_keys()]
        clashes = [key for key in cls.all_keys() if lower.count(key.lower()) > 1]
        if len(clashes) > 0:
            raise BitMaskError(
                f"{cls.__name__} cannot be converted to a BitFlagNameMap: the bit "
                f"names {clashes} differ only in case, and a map looks names up "
                "without regard to case."
            )
        # Created as extend_bit_flag_map creates a map, but without its
        # deprecation warning: _locked=False marks the map as being built,
        # and setting _locked locks it.
        members = {"_locked": False, "__module__": cls.__module__}
        for key, bit in cls.bits.items():
            members[key] = (1 << bit.position, bit.description)
        flag_name_map = BitFlagNameMeta.__new__(
            BitFlagNameMeta,
            cls.__name__ if name is None else name,
            (BitFlagNameMap,),
            members,
        )
        flag_name_map._locked = True
        return flag_name_map


def mask_or(mask1, mask2, **kwargs):
    """
    Combine two masks, keeping the bits of two masks of the same class.

    This is :func:`numpy.ma.mask_or` for masks that may be :class:`BitMask`
    instances.  Two masks of the same :class:`BitMask` subclass are combined
    with :data:`numpy.bitwise_or`, so that the result is a mask of that class
    with the bits of both.  Any other pair of masks is combined with
    :data:`numpy.logical_or`, giving a boolean array in which an element is
    masked where either mask is set; for a :class:`BitMask` that means any bit,
    declared or not.

    It is meant as the ``handle_mask`` of the arithmetic methods of
    :class:`~astropy.nddata.NDData` subclasses, such as
    :meth:`~astropy.nddata.NDArithmeticMixin.add`, where it keeps the bits of
    the operands' masks.

    Parameters
    ----------
    mask1, mask2 : array-like or :class:`BitMask`
        The masks.
    **kwargs
        Passed to the ufunc.

    Returns
    -------
    :class:`BitMask` or :class:`numpy.ndarray`
        The combined mask: a new instance of the masks' class for two masks of
        the same class, and a boolean array otherwise.

    Warns
    -----
    BitMaskWarning
        Issued for two masks of different classes, whose bits cannot be
        combined, so that the result is boolean.
    """
    if isinstance(mask1, BitMask) and isinstance(mask2, BitMask):
        if type(mask1) is type(mask2):
            return np.bitwise_or(mask1, mask2, **kwargs)
        warnings.warn(
            f"The masks are of two classes, {type(mask1).__name__} and "
            f"{type(mask2).__name__}, whose bits mean different things, so they "
            "were combined as booleans and the bits were dropped.",
            BitMaskWarning,
            stacklevel=2,
        )
    return np.logical_or(mask1, mask2, **kwargs)


# ----------------------------------------------------------------------
# The deprecated astropy.nddata.bitmask interface
#
# Everything below is the earlier content of this module, kept so that code
# written for it keeps working, unchanged, while it is deprecated; its tests
# are the last block of tests/test_bitmask.py.  The changes, each marked
# with a comment:
#
# - bitfield_to_boolean_mask, interpret_bit_flags and extend_bit_flag_map are
#   decorated with astropy's deprecated, and defining a BitFlagNameMap
#   subclass or adding to one with + issues an AstropyDeprecationWarning;
# - bitfield_to_boolean_mask calls interpret_bit_flags, and the map's +
#   operator extend_bit_flag_map, without the decorator, so that one call
#   issues one warning, which points at the caller.
# ----------------------------------------------------------------------

# Added for the deprecation: the astropy version that deprecates this
# interface.
_DEPRECATED_SINCE = "9.0"

_ENABLE_BITFLAG_CACHING = True
_SUPPORTED_FLAGS = int(np.bitwise_not(0, dtype="uint64", casting="unsafe"))


def _is_bit_flag(n):
    """
    Verifies if the input number is a bit flag (i.e., an integer number that is
    an integer power of 2).

    Parameters
    ----------
    n : int
        A positive integer number. Non-positive integers are considered not to
        be "flags".

    Returns
    -------
    bool
        ``True`` if input ``n`` is a bit flag and ``False`` if it is not.

    """
    if n < 1:
        return False

    return n.bit_count() == 1


def _is_int(n):
    return (isinstance(n, numbers.Integral) and not isinstance(n, bool)) or (
        isinstance(n, np.generic) and np.issubdtype(n, np.integer)
    )


class InvalidBitFlag(ValueError):
    """Indicates that a value is not an integer that is a power of 2."""


class BitFlag(int):
    """Bit flags: integer values that are powers of 2."""

    def __new__(cls, val, doc=None):
        if isinstance(val, tuple):
            if doc is not None:
                raise ValueError("Flag's doc string cannot be provided twice.")
            val, doc = val

        if not (_is_int(val) and _is_bit_flag(val)):
            raise InvalidBitFlag(
                f"Value '{val}' is not a valid bit flag: bit flag value must be "
                "an integral power of two."
            )

        s = int.__new__(cls, val)
        if doc is not None:
            s.__doc__ = doc
        return s


class BitFlagNameMeta(type):
    def __new__(cls, name, bases, members):
        # Added for the deprecation: defining a map is deprecated.  The base
        # class has no bases, and extend_bit_flag_map, which warns itself,
        # passes _locked=False.
        if len(bases) > 0 and members.get("_locked", True) is not False:
            warnings.warn(
                "BitFlagNameMap is deprecated and may be removed in a future "
                "version.  Use a BitMask subclass instead; "
                "BitMask.from_flag_name_map converts an existing map.",
                AstropyDeprecationWarning,
                stacklevel=2,
            )
        for k, v in members.items():
            if not k.startswith("_"):
                v = BitFlag(v)

        attr = [k for k in members.keys() if not k.startswith("_")]
        attrl = list(map(str.lower, attr))

        if _ENABLE_BITFLAG_CACHING:
            cache = {}

        for b in bases:
            for k, v in b.__dict__.items():
                if k.startswith("_"):
                    continue
                kl = k.lower()
                if kl in attrl:
                    idx = attrl.index(kl)
                    raise AttributeError(
                        f"Bit flag '{attr[idx]:s}' was already defined."
                    )
                if _ENABLE_BITFLAG_CACHING:
                    cache[kl] = v

        members = {
            k: v if k.startswith("_") else BitFlag(v) for k, v in members.items()
        }

        if _ENABLE_BITFLAG_CACHING:
            cache.update(
                {k.lower(): v for k, v in members.items() if not k.startswith("_")}
            )
            members = {"_locked": True, "__version__": "", **members, "_cache": cache}
        else:
            members = {"_locked": True, "__version__": "", **members}

        return super().__new__(cls, name, bases, members)

    def __setattr__(cls, name, val):
        if name == "_locked":
            return super().__setattr__(name, True)

        else:
            if name == "__version__":
                if cls._locked:
                    raise AttributeError("Version cannot be modified.")
                return super().__setattr__(name, val)

            err_msg = f"Bit flags are read-only. Unable to reassign attribute {name}"
            if cls._locked:
                raise AttributeError(err_msg)

        namel = name.lower()
        if _ENABLE_BITFLAG_CACHING:
            if not namel.startswith("_") and namel in cls._cache:
                raise AttributeError(err_msg)

        else:
            for b in cls.__bases__:
                if not namel.startswith("_") and namel in list(
                    map(str.lower, b.__dict__)
                ):
                    raise AttributeError(err_msg)
            if namel in list(map(str.lower, cls.__dict__)):
                raise AttributeError(err_msg)

        val = BitFlag(val)

        if _ENABLE_BITFLAG_CACHING and not namel.startswith("_"):
            cls._cache[namel] = val

        return super().__setattr__(name, val)

    def __getattr__(cls, name):
        if _ENABLE_BITFLAG_CACHING:
            flagnames = cls._cache
        else:
            flagnames = {k.lower(): v for k, v in cls.__dict__.items()}
            flagnames.update(
                {k.lower(): v for b in cls.__bases__ for k, v in b.__dict__.items()}
            )
        try:
            return flagnames[name.lower()]
        except KeyError:
            raise AttributeError(f"Flag '{name}' not defined")

    def __getitem__(cls, key):
        return cls.__getattr__(key)

    def __add__(cls, items):
        if not isinstance(items, dict):
            if not isinstance(items[0], (tuple, list)):
                items = [items]
            items = dict(items)

        # Changed for the deprecation: the warning points at the caller, and
        # the undecorated function does not warn again.
        warnings.warn(
            "Adding to a BitFlagNameMap is deprecated and may be removed in a "
            "future version.  Use a BitMask subclass instead.",
            AstropyDeprecationWarning,
            stacklevel=2,
        )
        return extend_bit_flag_map.__wrapped__(
            cls.__name__ + "_" + "_".join(list(items)), cls, **items
        )

    def __iadd__(cls, other):
        raise NotImplementedError(
            "Unary '+' is not supported. Use binary operator instead."
        )

    def __delattr__(cls, name):
        raise AttributeError(
            f"{cls.__name__}: cannot delete {cls.mro()[-2].__name__} member."
        )

    def __delitem__(cls, name):
        raise AttributeError(
            f"{cls.__name__}: cannot delete {cls.mro()[-2].__name__} member."
        )

    def __repr__(cls):
        return f"<{cls.mro()[-2].__name__} '{cls.__name__}'>"


class BitFlagNameMap(metaclass=BitFlagNameMeta):
    """
    A base class for bit flag name maps used to describe data quality (DQ)
    flags of images by providing a mapping from a mnemonic flag name to a flag
    value.

    Mapping for a specific instrument should subclass this class.
    Subclasses should define flags as class attributes with integer values
    that are powers of 2. Each bit flag may also contain a string
    comment following the flag value.

    Examples
    --------
        >>> from astropy.nddata.bitmask import BitFlagNameMap
        >>> class ST_DQ(BitFlagNameMap):
        ...     __version__ = '1.0.0'  # optional
        ...     CR = 1, 'Cosmic Ray'
        ...     CLOUDY = 4  # no docstring comment
        ...     RAINY = 8, 'Dome closed'
        ...
        >>> class ST_CAM1_DQ(ST_DQ):
        ...     HOT = 16
        ...     DEAD = 32

    """


@deprecated(_DEPRECATED_SINCE, alternative="a BitMask subclass")
def extend_bit_flag_map(cls_name, base_cls=BitFlagNameMap, **kwargs):
    """
    A convenience function for creating bit flags maps by subclassing an
    existing map and adding additional flags supplied as keyword arguments.

    Parameters
    ----------
    cls_name : str
        Class name of the bit flag map to be created.

    base_cls : BitFlagNameMap, optional
        Base class for the new bit flag map.

    **kwargs : int
        Each supplied keyword argument will be used to define bit flag
        names in the new map. In addition to bit flag names, ``__version__`` is
        allowed to indicate the version of the newly created map.

    Examples
    --------
        >>> from astropy.nddata.bitmask import extend_bit_flag_map
        >>> ST_DQ = extend_bit_flag_map('ST_DQ', __version__='1.0.0', CR=1, CLOUDY=4, RAINY=8)
        >>> ST_CAM1_DQ = extend_bit_flag_map('ST_CAM1_DQ', ST_DQ, HOT=16, DEAD=32)
        >>> ST_CAM1_DQ['HOT']  # <-- Access flags as dictionary keys
        16
        >>> ST_CAM1_DQ.HOT  # <-- Access flags as class attributes
        16

    """
    new_cls = BitFlagNameMeta.__new__(
        BitFlagNameMeta, cls_name, (base_cls,), {"_locked": False}
    )
    for k, v in kwargs.items():
        try:
            setattr(new_cls, k, v)
        except AttributeError as e:
            if new_cls[k] != int(v):
                raise e

    new_cls._locked = True
    return new_cls


@deprecated(_DEPRECATED_SINCE, alternative="BitMask.parse")
def interpret_bit_flags(bit_flags, flip_bits=None, flag_name_map=None):
    """
    Converts input bit flags to a single integer value (bit mask) or `None`.

    When input is a list of flags (either a Python list of integer flags or a
    string of comma-, ``'|'``-, or ``'+'``-separated list of flags),
    the returned bit mask is obtained by summing input flags.

    .. note::
        In order to flip the bits of the returned bit mask,
        for input of `str` type, prepend '~' to the input string. '~' must
        be prepended to the *entire string* and not to each bit flag! For
        input that is already a bit mask or a Python list of bit flags, set
        ``flip_bits`` for `True` in order to flip the bits of the returned
        bit mask.

    Parameters
    ----------
    bit_flags : int, str, list, None
        An integer bit mask or flag, `None`, a string of comma-, ``'|'``- or
        ``'+'``-separated list of integer bit flags or mnemonic flag names,
        or a Python list of integer bit flags. If ``bit_flags`` is a `str`
        and if it is prepended with '~', then the output bit mask will have
        its bits flipped (compared to simple sum of input flags).
        For input ``bit_flags`` that is already a bit mask or a Python list
        of bit flags, bit-flipping can be controlled through ``flip_bits``
        parameter.

        .. note::
            When ``bit_flags`` is a list of flag names, the ``flag_name_map``
            parameter must be provided.

        .. note::
            Only one flag separator is supported at a time. ``bit_flags``
            string should not mix ``','``, ``'+'``, and ``'|'`` separators.

    flip_bits : bool, None
        Indicates whether or not to flip the bits of the returned bit mask
        obtained from input bit flags. This parameter must be set to `None`
        when input ``bit_flags`` is either `None` or a Python list of flags.

    flag_name_map : BitFlagNameMap
         A `BitFlagNameMap` object that provides mapping from mnemonic
         bit flag names to integer bit values in order to translate mnemonic
         flags to numeric values when ``bit_flags`` that are comma- or
         '+'-separated list of mnemonic bit flag names.

    Returns
    -------
    bitmask : int or None
        Returns an integer bit mask formed from the input bit value or `None`
        if input ``bit_flags`` parameter is `None` or an empty string.
        If input string value was prepended with '~' (or ``flip_bits`` was set
        to `True`), then returned value will have its bits flipped
        (inverse mask).

    Examples
    --------
        >>> from astropy.nddata.bitmask import interpret_bit_flags, extend_bit_flag_map
        >>> ST_DQ = extend_bit_flag_map('ST_DQ', CR=1, CLOUDY=4, RAINY=8, HOT=16, DEAD=32)
        >>> "{0:016b}".format(0xFFFF & interpret_bit_flags(28))
        '0000000000011100'
        >>> "{0:016b}".format(0xFFFF & interpret_bit_flags('4,8,16'))
        '0000000000011100'
        >>> "{0:016b}".format(0xFFFF & interpret_bit_flags('CLOUDY,RAINY,HOT', flag_name_map=ST_DQ))
        '0000000000011100'
        >>> "{0:016b}".format(0xFFFF & interpret_bit_flags('~4,8,16'))
        '1111111111100011'
        >>> "{0:016b}".format(0xFFFF & interpret_bit_flags('~(4+8+16)'))
        '1111111111100011'
        >>> "{0:016b}".format(0xFFFF & interpret_bit_flags('~(CLOUDY+RAINY+HOT)',
        ... flag_name_map=ST_DQ))
        '1111111111100011'
        >>> "{0:016b}".format(0xFFFF & interpret_bit_flags([4, 8, 16]))
        '0000000000011100'
        >>> "{0:016b}".format(0xFFFF & interpret_bit_flags([4, 8, 16], flip_bits=True))
        '1111111111100011'

    """
    has_flip_bits = flip_bits is not None
    flip_bits = bool(flip_bits)
    allow_non_flags = False

    if _is_int(bit_flags):
        return ~int(bit_flags) if flip_bits else int(bit_flags)

    elif bit_flags is None:
        if has_flip_bits:
            raise TypeError(
                "Keyword argument 'flip_bits' must be set to 'None' when "
                "input 'bit_flags' is None."
            )
        return None

    elif isinstance(bit_flags, str):
        if has_flip_bits:
            raise TypeError(
                "Keyword argument 'flip_bits' is not permitted for "
                "comma-separated string lists of bit flags. Prepend '~' to "
                "the string to indicate bit-flipping."
            )

        bit_flags = str(bit_flags).strip()

        if bit_flags.upper() in ["", "NONE", "INDEF"]:
            return None

        # check whether bitwise-NOT is present and if it is, check that it is
        # in the first position:
        bitflip_pos = bit_flags.find("~")
        if bitflip_pos == 0:
            flip_bits = True
            bit_flags = bit_flags[1:].lstrip()
        else:
            if bitflip_pos > 0:
                raise ValueError("Bitwise-NOT must precede bit flag list.")
            flip_bits = False

        # basic check for correct use of parenthesis:
        while True:
            nlpar = bit_flags.count("(")
            nrpar = bit_flags.count(")")

            if nlpar == 0 and nrpar == 0:
                break

            if nlpar != nrpar:
                raise ValueError("Unbalanced parentheses in bit flag list.")

            lpar_pos = bit_flags.find("(")
            rpar_pos = bit_flags.rfind(")")
            if lpar_pos > 0 or rpar_pos < (len(bit_flags) - 1):
                raise ValueError(
                    "Incorrect syntax (incorrect use of parenthesis) in bit flag list."
                )

            bit_flags = bit_flags[1:-1].strip()

        if sum(k in bit_flags for k in "+,|") > 1:
            raise ValueError(
                "Only one type of bit flag separator may be used in one "
                "expression. Allowed separators are: '+', '|', or ','."
            )

        if "," in bit_flags:
            bit_flags = bit_flags.split(",")

        elif "+" in bit_flags:
            bit_flags = bit_flags.split("+")

        elif "|" in bit_flags:
            bit_flags = bit_flags.split("|")

        else:
            if bit_flags == "":
                raise ValueError(
                    "Empty bit flag lists not allowed when either bitwise-NOT "
                    "or parenthesis are present."
                )
            bit_flags = [bit_flags]

        bit_flags = [f.strip() for f in bit_flags]
        if flag_name_map is not None:
            try:
                int(bit_flags[0])
            except ValueError:
                bit_flags = [flag_name_map[f] for f in bit_flags]

        allow_non_flags = len(bit_flags) == 1

    elif hasattr(bit_flags, "__iter__"):
        if not all(_is_int(flag) for flag in bit_flags):
            if flag_name_map is not None and all(
                isinstance(flag, str) for flag in bit_flags
            ):
                bit_flags = [flag_name_map[f] for f in bit_flags]
            else:
                raise TypeError(
                    "Every bit flag in a list must be either an "
                    "integer flag value or a 'str' flag name."
                )

    else:
        raise TypeError("Unsupported type for argument 'bit_flags'.")

    bitset = set(map(int, bit_flags))
    if len(bitset) != len(bit_flags):
        warnings.warn("Duplicate bit flags will be ignored")

    bitmask = 0
    for v in bitset:
        if not _is_bit_flag(v) and not allow_non_flags:
            raise ValueError(
                f"Input list contains invalid (not powers of two) bit flag: {v}"
            )
        bitmask += v

    if flip_bits:
        bitmask = ~bitmask

    return bitmask


@deprecated(_DEPRECATED_SINCE, alternative="BitMask.flagged")
def bitfield_to_boolean_mask(  # ruff: ignore[PLR0917]
    bitfield,
    ignore_flags=0,
    flip_bits=None,
    good_mask_value=False,
    dtype=np.bool_,
    flag_name_map=None,
):
    """
    bitfield_to_boolean_mask(bitfield, ignore_flags=None, flip_bits=None, \
good_mask_value=False, dtype=numpy.bool_)
    Converts an array of bit fields to a boolean (or integer) mask array
    according to a bit mask constructed from the supplied bit flags (see
    ``ignore_flags`` parameter).

    This function is particularly useful to convert data quality arrays to
    boolean masks with selective filtering of DQ flags.

    Parameters
    ----------
    bitfield : ndarray
        An array of bit flags. By default, values different from zero are
        interpreted as "bad" values and values equal to zero are considered
        as "good" values. However, see ``ignore_flags`` parameter on how to
        selectively ignore some bits in the ``bitfield`` array data.

    ignore_flags : int, str, list, None (default = 0)
        An integer bit mask, `None`, a Python list of bit flags, a comma-,
        or ``'|'``-separated, ``'+'``-separated string list of integer
        bit flags or mnemonic flag names that indicate what bits in the input
        ``bitfield`` should be *ignored* (i.e., zeroed), or `None`.

        .. note::
            When ``bit_flags`` is a list of flag names, the ``flag_name_map``
            parameter must be provided.

        | Setting ``ignore_flags`` to `None` effectively will make
          `bitfield_to_boolean_mask` interpret all ``bitfield`` elements
          as "good" regardless of their value.

        | When ``ignore_flags`` argument is an integer bit mask, it will be
          combined using bitwise-NOT and bitwise-AND with each element of the
          input ``bitfield`` array (``~ignore_flags & bitfield``). If the
          resultant bitfield element is non-zero, that element will be
          interpreted as a "bad" in the output boolean mask and it will be
          interpreted as "good" otherwise. ``flip_bits`` parameter may be used
          to flip the bits (``bitwise-NOT``) of the bit mask thus effectively
          changing the meaning of the ``ignore_flags`` parameter from "ignore"
          to "use only" these flags.

        .. note::

            Setting ``ignore_flags`` to 0 effectively will assume that all
            non-zero elements in the input ``bitfield`` array are to be
            interpreted as "bad".

        | When ``ignore_flags`` argument is a Python list of integer bit
          flags, these flags are added together to create an integer bit mask.
          Each item in the list must be a flag, i.e., an integer that is an
          integer power of 2. In order to flip the bits of the resultant
          bit mask, use ``flip_bits`` parameter.

        | Alternatively, ``ignore_flags`` may be a string of comma- or
          ``'+'``(or ``'|'``)-separated list of integer bit flags that should
          be added (bitwise OR) together to create an integer bit mask.
          For example, both ``'4,8'``, ``'4|8'``, and ``'4+8'`` are equivalent
          and indicate that bit flags 4 and 8 in the input ``bitfield``
          array should be ignored when generating boolean mask.

        .. note::

            ``'None'``, ``'INDEF'``, and empty (or all white space) strings
            are special values of string ``ignore_flags`` that are
            interpreted as `None`.

        .. note::

            Each item in the list must be a flag, i.e., an integer that is an
            integer power of 2. In addition, for convenience, an arbitrary
            **single** integer is allowed and it will be interpreted as an
            integer bit mask. For example, instead of ``'4,8'`` one could
            simply provide string ``'12'``.

        .. note::
            Only one flag separator is supported at a time. ``ignore_flags``
            string should not mix ``','``, ``'+'``, and ``'|'`` separators.

        .. note::

            When ``ignore_flags`` is a `str` and when it is prepended with
            '~', then the meaning of ``ignore_flags`` parameters will be
            reversed: now it will be interpreted as a list of bit flags to be
            *used* (or *not ignored*) when deciding which elements of the
            input ``bitfield`` array are "bad". Following this convention,
            an ``ignore_flags`` string value of ``'~0'`` would be equivalent
            to setting ``ignore_flags=None``.

        .. warning::

            Because prepending '~' to a string ``ignore_flags`` is equivalent
            to setting ``flip_bits`` to `True`, ``flip_bits`` cannot be used
            with string ``ignore_flags`` and it must be set to `None`.

    flip_bits : bool, None (default = None)
        Specifies whether or not to invert the bits of the bit mask either
        supplied directly through ``ignore_flags`` parameter or built from the
        bit flags passed through ``ignore_flags`` (only when bit flags are
        passed as Python lists of integer bit flags). Occasionally, it may be
        useful to *consider only specific bit flags* in the ``bitfield``
        array when creating a boolean mask as opposed to *ignoring* specific
        bit flags as ``ignore_flags`` behaves by default. This can be achieved
        by inverting/flipping the bits of the bit mask created from
        ``ignore_flags`` flags which effectively changes the meaning of the
        ``ignore_flags`` parameter from "ignore" to "use only" these flags.
        Setting ``flip_bits`` to `None` means that no bit flipping will be
        performed. Bit flipping for string lists of bit flags must be
        specified by prepending '~' to string bit flag lists
        (see documentation for ``ignore_flags`` for more details).

        .. warning::
            This parameter can be set to either `True` or `False` **ONLY** when
            ``ignore_flags`` is either an integer bit mask or a Python
            list of integer bit flags. When ``ignore_flags`` is either
            `None` or a string list of flags, ``flip_bits`` **MUST** be set
            to `None`.

    good_mask_value : int, bool (default = False)
        This parameter is used to derive the values that will be assigned to
        the elements in the output boolean mask array that correspond to the
        "good" bit fields (that are 0 after zeroing bits specified by
        ``ignore_flags``) in the input ``bitfield`` array. When
        ``good_mask_value`` is non-zero or ``numpy.True_`` then values in the
        output boolean mask array corresponding to "good" bit fields in
        ``bitfield`` will be ``numpy.True_`` (if ``dtype`` is ``numpy.bool_``)
        or 1 (if ``dtype`` is of numerical type) and values of corresponding
        to "bad" flags will be ``numpy.False_`` (or 0). When
        ``good_mask_value`` is zero or ``numpy.False_`` then the values
        in the output boolean mask array corresponding to "good" bit fields
        in ``bitfield`` will be ``numpy.False_`` (if ``dtype`` is
        ``numpy.bool_``) or 0 (if ``dtype`` is of numerical type) and values
        of corresponding to "bad" flags will be ``numpy.True_`` (or 1).

    dtype : data-type (default = ``numpy.bool_``)
        The desired data-type for the output binary mask array.

    flag_name_map : BitFlagNameMap
         A `BitFlagNameMap` object that provides mapping from mnemonic
         bit flag names to integer bit values in order to translate mnemonic
         flags to numeric values when ``bit_flags`` that are comma- or
         '+'-separated list of mnemonic bit flag names.

    Returns
    -------
    mask : ndarray
        Returns an array of the same dimensionality as the input ``bitfield``
        array whose elements can have two possible values,
        e.g., ``numpy.True_`` or ``numpy.False_`` (or 1 or 0 for integer
        ``dtype``) according to values of to the input ``bitfield`` elements,
        ``ignore_flags`` parameter, and the ``good_mask_value`` parameter.

    Examples
    --------
        >>> from astropy.nddata import bitmask
        >>> import numpy as np
        >>> dqarr = np.asarray([[0, 0, 1, 2, 0, 8, 12, 0],
        ...                     [10, 4, 0, 0, 0, 16, 6, 0]])
        >>> flag_map = bitmask.extend_bit_flag_map(
        ...     'ST_DQ', CR=2, CLOUDY=4, RAINY=8, HOT=16, DEAD=32
        ... )
        >>> bitmask.bitfield_to_boolean_mask(dqarr, ignore_flags=0,
        ...                                  dtype=int)
        array([[0, 0, 1, 1, 0, 1, 1, 0],
               [1, 1, 0, 0, 0, 1, 1, 0]])
        >>> bitmask.bitfield_to_boolean_mask(dqarr, ignore_flags=0,
        ...                                  dtype=bool)
        array([[False, False,  True,  True, False,  True,  True, False],
               [ True,  True, False, False, False,  True,  True, False]]...)
        >>> bitmask.bitfield_to_boolean_mask(dqarr, ignore_flags=6,
        ...                                  good_mask_value=0, dtype=int)
        array([[0, 0, 1, 0, 0, 1, 1, 0],
               [1, 0, 0, 0, 0, 1, 0, 0]])
        >>> bitmask.bitfield_to_boolean_mask(dqarr, ignore_flags=~6,
        ...                                  good_mask_value=0, dtype=int)
        array([[0, 0, 0, 1, 0, 0, 1, 0],
               [1, 1, 0, 0, 0, 0, 1, 0]])
        >>> bitmask.bitfield_to_boolean_mask(dqarr, ignore_flags=6, dtype=int,
        ...                                  flip_bits=True, good_mask_value=0)
        array([[0, 0, 0, 1, 0, 0, 1, 0],
               [1, 1, 0, 0, 0, 0, 1, 0]])
        >>> bitmask.bitfield_to_boolean_mask(dqarr, ignore_flags='~(2+4)',
        ...                                  good_mask_value=0, dtype=int)
        array([[0, 0, 0, 1, 0, 0, 1, 0],
               [1, 1, 0, 0, 0, 0, 1, 0]])
        >>> bitmask.bitfield_to_boolean_mask(dqarr, ignore_flags=[2, 4],
        ...                                  flip_bits=True, good_mask_value=0,
        ...                                  dtype=int)
        array([[0, 0, 0, 1, 0, 0, 1, 0],
               [1, 1, 0, 0, 0, 0, 1, 0]])
        >>> bitmask.bitfield_to_boolean_mask(dqarr, ignore_flags='~(CR,CLOUDY)',
        ...                                  good_mask_value=0, dtype=int,
        ...                                  flag_name_map=flag_map)
        array([[0, 0, 0, 1, 0, 0, 1, 0],
               [1, 1, 0, 0, 0, 0, 1, 0]])
        >>> bitmask.bitfield_to_boolean_mask(dqarr, ignore_flags='~(CR+CLOUDY)',
        ...                                  good_mask_value=0, dtype=int,
        ...                                  flag_name_map=flag_map)
        array([[0, 0, 0, 1, 0, 0, 1, 0],
               [1, 1, 0, 0, 0, 0, 1, 0]])

    """
    bitfield = np.asarray(bitfield)
    if not np.issubdtype(bitfield.dtype, np.integer):
        raise TypeError("Input bitfield array must be of integer type.")

    # Changed for the deprecation: the undecorated function, so one call
    # warns once.
    ignore_mask = interpret_bit_flags.__wrapped__(
        ignore_flags, flip_bits=flip_bits, flag_name_map=flag_name_map
    )

    if ignore_mask is None:
        if good_mask_value:
            mask = np.ones_like(bitfield, dtype=dtype)
        else:
            mask = np.zeros_like(bitfield, dtype=dtype)
        return mask

    # filter out bits beyond the maximum supported by the data type:
    ignore_mask = ignore_mask & _SUPPORTED_FLAGS

    # invert the "ignore" mask:
    ignore_mask = np.bitwise_not(
        ignore_mask, dtype=bitfield.dtype.type, casting="unsafe"
    )

    mask = np.empty_like(bitfield, dtype=np.bool_)
    np.bitwise_and(bitfield, ignore_mask, out=mask, casting="unsafe")

    if good_mask_value:
        np.logical_not(mask, out=mask)

    return mask.astype(dtype=dtype, subok=False, copy=False)

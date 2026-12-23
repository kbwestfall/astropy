# Licensed under a 3-clause BSD style license - see LICENSE.rst
"""
Tests for :class:`~astropy.nddata.BitMask`, :class:`~astropy.nddata.BitSelector`
and :class:`~astropy.nddata.BitPlane`.

The last block tests the deprecated interface of this module
(:func:`~astropy.nddata.bitfield_to_boolean_mask`,
:func:`~astropy.nddata.interpret_bit_flags`,
:class:`~astropy.nddata.BitFlagNameMap` and
:func:`~astropy.nddata.extend_bit_flag_map`), and goes when it does.
"""

import inspect
import itertools
import pickle
import re
import warnings

import numpy as np
import pytest
from numpy.testing import assert_array_equal

from astropy.io import fits
from astropy.nddata import (
    BitDef,
    BitFlagNameMap,
    BitMask,
    BitMaskCodingError,
    BitMaskError,
    BitMaskWarning,
    BitPlane,
    BitSelector,
    bitfield_to_boolean_mask,
    bitmask,
    extend_bit_flag_map,
    interpret_bit_flags,
    mask_or,
)
from astropy.utils.exceptions import AstropyDeprecationWarning


class ExampleBitMask(BitMask):
    """A mask with a retired bit, to exercise the value-stability rule."""

    prefix = "EXBIT"
    bits = [
        BitDef("NODATA", 0, "Pixel has no data"),
        BitDef("CR", 1, "Pixel contaminated by a cosmic ray"),
        BitDef(
            "OLDFLAG", 2, "Pixel was rejected by a since-removed test", retired=True
        ),
        BitDef("LOWSNR", 3, "Pixel has low signal-to-noise"),
    ]


class OtherBitMask(BitMask):
    """A second definition, to check that definitions are not mixed."""

    bits = [
        BitDef("NODATA", 0, "Pixel has no data"),
        BitDef("CR", 1, "Pixel hit by a cosmic ray"),
    ]


class ImageBitMask(BitMask):
    """The seven-bit CCD mask of the comparison scripts."""

    prefix = "MASK"
    bits = [
        BitDef("NODATA", 0, "Pixel has no data"),
        BitDef("BPM", 1, "Pixel marked as bad by instrument team"),
        BitDef("MINCOUNTS", 2, "Pixel below instrument minimum value"),
        BitDef("SATURATED", 3, "Pixel is saturated"),
        BitDef("COSMICRAY", 4, "Pixel is affected by a cosmic ray"),
        BitDef("NOTFINITE", 5, "Pixel value is not finite"),
        BitDef("USER", 6, "Pixel masked by user"),
    ]


class Full64BitMask(BitMask):
    """A mask using all 64 bits, so that bit 63 is the sign bit of int64."""

    prefix = "F"
    bits = [BitDef(f"B{i}", i, f"Bit {i}") for i in range(64)]


# ----------------------------------------------------------------------
# Declaration
# ----------------------------------------------------------------------
def test_bit_positions_are_declared():
    """Each bit's position is the one its BitDef gives."""
    assert ExampleBitMask.bit("NODATA") == 0, "NODATA is not bit 0"
    assert ExampleBitMask.bit("CR") == 1, "CR is not bit 1"
    assert ExampleBitMask.bit("LOWSNR") == 3, (
        "A retired bit did not hold its position; the bits after it shifted"
    )


def test_retired_bits_are_excluded_but_hold_their_place():
    """
    A retired bit keeps its position so that stored masks stay interpretable.

    Removing it outright would renumber every later bit and silently
    reinterpret every mask already written to a file.
    """
    assert ExampleBitMask.keys() == ["NODATA", "CR", "LOWSNR"], (
        "Retired bit was not excluded from the bits that can be set"
    )
    assert ExampleBitMask.all_keys() == ["NODATA", "CR", "OLDFLAG", "LOWSNR"], (
        "Retired bit was dropped from the full layout rather than kept in place"
    )
    assert ExampleBitMask.nbits == 4, (
        "nbits should count the retired bit, since it still occupies a position"
    )
    assert ExampleBitMask.is_retired("OLDFLAG"), (
        "Retired bit was not recognized as retired"
    )
    assert not ExampleBitMask.is_retired("CR"), "A live bit was reported as retired"


def test_retired_bit_can_be_read_and_cleared_but_not_set():
    """
    A retired bit counts when reading, and can be cleared, but never set again.

    Files written before the retirement may have it set, so reading it must
    work; setting it would put it into a new file.
    """
    values = np.array([0, 4, 5], dtype=np.uint8)
    assert_array_equal(
        ExampleBitMask.flagged(values, flag="OLDFLAG"),
        [False, True, True],
        err_msg="A retired bit could not be tested by name",
    )
    assert_array_equal(
        ExampleBitMask.turn_off(values, "OLDFLAG"),
        [0, 0, 1],
        err_msg="A retired bit could not be cleared",
    )
    with pytest.raises(BitMaskError, match="Retired"):
        ExampleBitMask.turn_on(values, "OLDFLAG")
    with pytest.raises(BitMaskError, match="Retired"):
        ExampleBitMask.toggle(values, "OLDFLAG")
    assert_array_equal(
        ExampleBitMask.flagged(values),
        [False, True, True],
        err_msg="With no flag, a retired bit was not tested",
    )
    assert ExampleBitMask.flagged_bits(np.uint8(5)) == ["NODATA", "OLDFLAG"], (
        "flagged_bits did not report a retired bit"
    )
    assert len(ExampleBitMask.unpack(values)) == 4, "unpack left out a retired bit"
    assert "OLDFLAG" in str(ExampleBitMask.any_of()), (
        "any_of() with no bits left out a retired bit"
    )
    assert "OLDFLAG" not in ExampleBitMask.keys(), "keys() includes a retired bit"
    with pytest.raises(BitMaskError, match="Retired"):
        ExampleBitMask.turn_on(values, ExampleBitMask.any_of())


def test_retired_bit_keeps_its_description():
    """
    Retiring a bit must not discard what it meant.

    A mask written before the bit was retired still has it set, so reading that
    file requires knowing what the bit recorded.
    """
    bit = ExampleBitMask.bits["OLDFLAG"]
    assert bit.retired, "The bit is not marked as retired"
    assert "since-removed test" in bit.description, (
        "The original meaning of the bit was lost when it was retired"
    )


class GappedBitMask(BitMask):
    """A mask declared out of order, leaving positions 1, 3 and 5 reserved."""

    prefix = "GAP"
    bits = [
        BitDef("NODATA", 0, "Pixel has no data"),
        BitDef("COSMICRAY", 4, "Pixel is affected by a cosmic ray"),
        BitDef("OLDFLAG", 2, "Pixel failed a retired test", retired=True),
        BitDef("BLEED", 6, "Pixel is in a charge bleed"),
    ]


def test_bit_declaration():
    """A BitDef is immutable, compares by value, pickles and shows its arguments."""
    bit = BitDef("CR", 4, "Cosmic ray", retired=True)
    assert repr(bit) == "BitDef('CR', 4, 'Cosmic ray', retired=True)", (
        "A BitDef's repr does not show its arguments"
    )
    assert repr(BitDef("CR", 4, "Cosmic ray")) == "BitDef('CR', 4, 'Cosmic ray')", (
        "A BitDef's repr shows the default retired"
    )
    assert (bit.name, bit.position, bit.description, bit.retired) == (
        "CR",
        4,
        "Cosmic ray",
        True,
    ), "A BitDef did not keep its arguments"
    assert bit == BitDef(
        name="CR", position=4, description="Cosmic ray", retired=True
    ), "Equal Bits differ, or keywords are not accepted"
    assert bit != BitDef("CR", 4, "Cosmic ray"), "Bits differing in retired are equal"
    assert bit != BitDef("COSMIC", 4, "Cosmic ray", retired=True), (
        "Bits differing in name are equal"
    )
    assert hash(bit) == hash(BitDef("CR", 4, "Cosmic ray", retired=True)), (
        "Equal Bits hash differently"
    )
    assert pickle.loads(pickle.dumps(bit)) == bit, "A BitDef did not pickle"
    with pytest.raises(AttributeError):
        bit.retired = False
    with pytest.raises(TypeError):
        BitDef("CR", 4)


@pytest.mark.parametrize(
    ("args", "match"),
    [
        ((3, 0, "x"), "name must be a string"),
        (("A", True, "x"), "position of 'A' must be an integer"),
        (("A", 64, "x"), "from 0 to 63"),
        (("A", -1, "x"), "from 0 to 63"),
        (("A", 0, 3), "description of 'A' must be a string"),
        (("A", 0, "x", 1), "retired must be True or False"),
    ],
)
def test_bit_rejects_bad_arguments(args, match):
    """A BitDef checks the types of its arguments when it is made."""
    with pytest.raises(BitMaskCodingError, match=match):
        BitDef(*args)


def test_bit_leaves_name_checks_to_the_class():
    """A BitDef accepts any string as a name; the class checks it."""
    bit = BitDef("not a name", 0, "x")
    with pytest.raises(BitMaskCodingError, match="identifier"):

        class Bad(BitMask):
            bits = [bit]


def test_declared_positions():
    """Positions may leave gaps, and bits are stored in position order."""
    B = GappedBitMask
    assert B.all_keys() == ["NODATA", "OLDFLAG", "COSMICRAY", "BLEED"], (
        "Bits are not in position order"
    )
    assert [B.bit(key) for key in B.all_keys()] == [0, 2, 4, 6], (
        "The declared positions were not used"
    )
    assert B.keys() == ["NODATA", "COSMICRAY", "BLEED"], "keys() is wrong"
    assert B.max_value == 0b1010101, "max_value is not the declared bits"
    assert B.nbits == 4, "nbits is not the number of declared bits"
    assert B.bits["COSMICRAY"] == BitDef(
        "COSMICRAY", 4, "Pixel is affected by a cosmic ray"
    ), "bits does not map names to their BitDef"
    assert list(B.bits) == B.all_keys(), "bits is not in position order"
    assert_array_equal(
        B.flagged(np.array([1, 2, 4, 64], dtype=np.uint8)),
        [True, False, True, True],
        err_msg="A reserved position was tested by flagged()",
    )
    with pytest.raises(BitMaskError, match=r"does not declare: \[1\]"):
        B.from_value(2)


def test_minimum_dtype_follows_the_highest_position():
    """The type must reach the highest position, not just hold nbits bits."""

    class Sparse(BitMask):
        bits = [BitDef("LOW", 0, "Low"), BitDef("HIGH", 12, "High")]

    assert Sparse.minimum_dtype() is np.uint16, "A bit at position 12 needs 16 bits"
    assert Sparse.minimum_dtype(signed=True) is np.int16, (
        "A bit at position 12 fits a signed 16-bit type"
    )


def test_duplicate_positions_are_rejected():
    """Two bits cannot share a position."""
    with pytest.raises(BitMaskCodingError, match=r"position \[3\]"):

        class Clash(BitMask):
            bits = [BitDef("A", 3, "a"), BitDef("B", 3, "b")]


def test_duplicate_names_are_rejected():
    """Two bits cannot share a name."""
    with pytest.raises(BitMaskCodingError, match=r"named \['A'\]"):

        class Clash(BitMask):
            bits = [BitDef("A", 0, "a"), BitDef("A", 1, "b")]


@pytest.mark.parametrize(
    "bits",
    [
        {"A": "a"},
        {"A": BitDef("A", 0, "a")},
        ["A"],
        "A",
        [BitDef("A", 0, "a"), "B"],
    ],
    ids=["dict-of-str", "dict-of-bit", "list-of-str", "str", "mixed-list"],
)
def test_bits_must_be_a_list_of_bits(bits):
    """bits is declared only as a list (or tuple) of BitDef objects."""
    with pytest.raises(BitMaskCodingError, match="must be a list of BitDef objects"):
        type("Wrong", (BitMask,), {"bits": bits})


def test_bits_may_be_a_tuple():
    """A tuple of BitDef objects is accepted as well as a list."""
    Tupled = type("Tupled", (BitMask,), {"bits": (BitDef("A", 0, "a"),)})
    assert Tupled.all_keys() == ["A"], "A tuple of Bits was not accepted"


def test_extending_a_declaration():
    """A subclass extends its base's bits; one that declares none keeps them."""

    class Extended(GappedBitMask):
        bits = [*GappedBitMask.bits.values(), BitDef("HOT", 9, "Hot pixel")]

    class WithMethod(ExampleBitMask):
        def bad(self):
            return self.flagged(flag="NODATA")

    assert Extended.bit("HOT") == 9, "An extended class lost the new bit"
    assert Extended.is_retired("OLDFLAG"), "Extending lost a retirement"
    assert WithMethod.bits == ExampleBitMask.bits, (
        "A subclass declaring no bits did not keep its base's"
    )
    assert WithMethod.CR.bitmask is WithMethod, (
        "A subclass declaring no bits has no bit attributes of its own"
    )


def test_retired_prefix_is_plain_text():
    """A description starting with [RETIRED] is ordinary text."""

    class OldStyle(BitMask):
        bits = [BitDef("A", 0, "[RETIRED] Once a test")]

    assert not OldStyle.is_retired("A"), "The old prefix still retires a bit"
    assert OldStyle.keys() == ["A"], "The old prefix removed a bit from keys()"


def test_header_with_gaps_and_retired_bits():
    """A reserved position has no card; a retired bit's comment is marked."""
    hdr = GappedBitMask.to_header()
    assert [key for key in hdr if key != "GAPH"] == [
        "GAP00",
        "GAP02",
        "GAP04",
        "GAP06",
    ], "The cards do not follow the declared positions"
    assert hdr.comments["GAP02"].startswith("[RETIRED] "), (
        "A retired bit's comment is not marked"
    )
    assert GappedBitMask.parse_header(hdr) == {
        0: "NODATA",
        2: "OLDFLAG",
        4: "COSMICRAY",
        6: "BLEED",
    }, "parse_header did not read the positions"
    GappedBitMask.validate_header(hdr)


def test_undeclared_bits_warn_when_a_mask_is_given_an_array():
    """The warning gives the number of values and the undeclared bits."""
    raw = np.array([1, 2, 16, 32, 0], dtype=np.uint8)
    with pytest.warns(BitMaskWarning, match=r"2 of 5 values .* declare: \[1, 5\]"):
        mask = GappedBitMask(raw)
    assert_array_equal(
        mask.flagged(),
        [True, False, True, False, False],
        err_msg="flagged() did not ignore the undeclared bits",
    )
    assert_array_equal(
        mask.undeclared(),
        [False, True, False, True, False],
        err_msg="undeclared() on an instance is wrong",
    )
    with pytest.warns(BitMaskWarning, match=r"1 of 1 values .* declare: \[3\]"):
        mask.array = np.array([8], dtype=np.uint8)
    mask.array = np.zeros(3, dtype=np.uint8)
    with pytest.warns(BitMaskWarning, match=r"1 of 1 values .* declare: \[7\]"):
        mask[1] = 128
    assert mask.array[1] == 128, "Assigning values with undeclared bits failed"


def test_undeclared_bits_in_a_signed_mask():
    """In a signed mask the sign bit is undeclared unless it is declared."""
    with pytest.warns(BitMaskWarning, match=r"declare: \[4, 5, 6, 7\]"):
        ExampleBitMask(np.array([-1, 0], dtype=np.int8))


def test_no_warning_without_undeclared_bits(recwarn):
    """Clean values, and masks derived from a mask, are not checked again."""
    mask = ExampleBitMask(np.array([1, 2, 4, 8], dtype=np.uint8))
    with pytest.warns(BitMaskWarning):
        stray = ExampleBitMask(np.array([16, 0, 0, 0], dtype=np.uint8))
    recwarn.clear()
    stray[1:]
    stray.copy()
    stray | mask
    ~stray
    ExampleBitMask(stray)
    mask[0] = 2
    assert len(recwarn.list) == 0, (
        f"An unexpected warning: {[str(w.message) for w in recwarn.list]}"
    )


def test_undeclared_on_raw_values():
    """The class form checks raw values, without a warning."""
    assert_array_equal(
        GappedBitMask.undeclared(np.array([0, 1, 2, 128], dtype=np.uint8)),
        [False, False, True, True],
        err_msg="undeclared() on raw values is wrong",
    )
    assert GappedBitMask.undeclared(8), "undeclared() on a Python int is wrong"
    assert not GappedBitMask.undeclared(np.uint8(5)), (
        "undeclared() reported a declared bit"
    )


def test_flagged_invert():
    """invert=True gives where the selection is not met."""
    values = np.array([0, 1, 2, 3], dtype=np.uint8)
    B = ExampleBitMask
    assert_array_equal(
        B.flagged(values, flag="NODATA", invert=True),
        [True, False, True, False],
        err_msg="invert did not invert",
    )
    assert_array_equal(
        B.flagged(values, flag=B.any_of(B.CR).none_of(B.NODATA), invert=True),
        [True, True, False, True],
        err_msg="invert with a none-of part is wrong",
    )
    assert B.flagged(1, flag="CR", invert=True), "invert on a scalar is wrong"
    mask = B(values)
    assert_array_equal(
        mask.flagged(invert=True),
        [True, False, False, False],
        err_msg="invert on an instance is wrong",
    )


def test_info_table():
    """info(format='table') gives one row per declared bit."""
    table = GappedBitMask.info(format="table")
    assert table.colnames == ["bit", "value", "name", "description", "retired"], (
        "The table has the wrong columns"
    )
    assert_array_equal(table["bit"], [0, 2, 4, 6], err_msg="Wrong bit column")
    assert_array_equal(table["value"], [1, 4, 16, 64], err_msg="Wrong value column")
    assert_array_equal(
        table["retired"], [False, True, False, False], err_msg="Wrong retired column"
    )
    assert table["value"].dtype == np.uint64, "The value column is not uint64"
    assert Full64BitMask.info(format="table")["value"][-1] == 2**63, (
        "Bit 63's value did not fit"
    )


def test_info_long_marks_retired_bits(capsys):
    """info() prints every bit and marks the retired ones."""
    assert GappedBitMask.info() is None, "info() returned something"
    printed = capsys.readouterr().out
    assert "Bit: OLDFLAG = 2 (retired)" in printed, "A retired bit is not marked"
    assert "Bit: BLEED = 6\n" in printed, "An active bit is marked"


def test_info_rejects_unknown_format():
    with pytest.raises(BitMaskError, match="Unknown format"):
        GappedBitMask.info(format="short")


@pytest.mark.parametrize("name", ["parse", "undeclared", "all_of", "odd_of"])
def test_new_methods_are_reserved_names(name):
    """Phase 2's methods cannot be bit names."""
    with pytest.raises(BitMaskCodingError, match=name):
        type("Clash", (BitMask,), {"bits": [BitDef(name, 0, "a bit")]})


def test_unknown_bit_is_rejected():
    """An undeclared bit name is an error, not a silently ignored no-op."""
    with pytest.raises(BitMaskError, match="not a bit of"):
        ExampleBitMask.bit("NO_SUCH_BIT")
    with pytest.raises(BitMaskError, match="Unrecognized"):
        ExampleBitMask.flagged(np.zeros(3, dtype=int), flag="NO_SUCH_BIT")


@pytest.mark.parametrize(
    ("call", "start"),
    [
        (lambda B: B.bit("HOT"), "HOT is not a bit of ExampleBitMask."),
        (lambda B: B.is_retired("HOT"), "HOT is not a bit of ExampleBitMask."),
        (lambda B: B.any_of("HOT"), "Unrecognized bits for ExampleBitMask: ['HOT']."),
    ],
)
def test_unknown_bit_message_lists_every_bit(call, start):
    """
    The message names every declared bit, in bit order, with retired bits
    included, since they can be named, and marked, since they can't be set.
    """
    with pytest.raises(BitMaskError) as error:
        call(ExampleBitMask)
    assert str(error.value) == (
        f"{start}  Valid bits are: NODATA, CR, OLDFLAG (retired), LOWSNR."
    ), "The message for an unknown bit did not list every declared bit"


_PLANES = ExampleBitMask(np.array([0, 1, 2], dtype=np.uint8))


@pytest.mark.parametrize(
    ("flag", "match"),
    [
        (_PLANES.NODATA | _PLANES.CR, "not an array of bool.*take selectors"),
        (_PLANES.NODATA, "not a BitPlane.*take selectors"),
        (3, "not the raw value 3.*from_value"),
        ([True], "not an object of type bool.*take selectors"),
        ([None], "not an object of type NoneType"),
        (np.array([1, 2]), "not an array of int64"),
    ],
)
def test_flag_of_the_wrong_type_is_rejected(flag, match):
    """A flag that is not a name or selector says what it was, and what to use."""
    with pytest.raises(BitMaskError, match=match):
        ExampleBitMask.flagged(np.zeros(3, dtype=int), flag=flag)


def test_flag_array_of_names_is_accepted():
    """An array of strings is a list of names."""
    assert_array_equal(
        ExampleBitMask.flagged(np.array([1, 2, 4]), flag=np.array(["NODATA", "CR"])),
        [True, True, False],
        err_msg="An array of bit names was not accepted as a flag",
    )


def test_too_many_bits_fails_when_the_class_is_declared():
    """More than 64 bits cannot fit: the 65th has no position left."""
    with pytest.raises(BitMaskCodingError, match="from 0 to 63"):

        class TooMany(BitMask):
            bits = [BitDef(f"B{i}", i, f"Bit {i}") for i in range(65)]


def test_sixty_four_bits_are_allowed():
    """Exactly 64 bits fill a 64-bit integer and are accepted."""
    assert Full64BitMask.nbits == 64, "A 64-bit declaration did not count 64 bits"
    assert Full64BitMask.keys()[-1] == "B63", "The last of 64 bits is not bit 63"


@pytest.mark.parametrize(
    "name",
    ["1BAD", "BAD NAME", "BAD-NAME", "class", "", "B" * 69],
)
def test_invalid_bit_names_fail_when_the_class_is_declared(name):
    """
    A bit name must be an identifier of at most 68 characters.

    Each bit becomes an attribute of its class, so a name that cannot be an
    attribute would make the bit unreachable.
    """
    declared = name
    with pytest.raises(BitMaskCodingError, match="bit name"):

        class Invalid(BitMask):
            bits = [BitDef(declared, 0, "A bit")]


@pytest.mark.parametrize("name", ["_wrap", "_HIDDEN", "__init__"])
def test_bit_names_cannot_begin_with_an_underscore(name):
    """A leading underscore is refused, so a bit cannot replace a private name."""
    declared = name
    with pytest.raises(BitMaskCodingError, match="begins with an underscore"):

        class Private(BitMask):
            bits = [BitDef(declared, 0, "A bit")]


def test_bit_names_may_use_any_case():
    """Names are case-sensitive and may be lower or mixed case."""

    class Mixed(BitMask):
        bits = [
            BitDef("low", 0, "Lower case"),
            BitDef("Mixed", 1, "Mixed case"),
            BitDef("B" * 68, 2, "Longest allowed"),
        ]

    assert Mixed.bit("Mixed") == 1, "A mixed-case name was not accepted"
    with pytest.raises(BitMaskError, match="Unrecognized"):
        Mixed.flagged(0, flag="LOW")


@pytest.mark.parametrize(
    "name", ["flagged", "shape", "array", "any_of", "all_of", "keys"]
)
def test_bit_names_cannot_replace_bitmask_attributes(name):
    """A bit named like a BitMask attribute would replace it, so it is refused."""
    declared = name
    with pytest.raises(BitMaskCodingError, match="BitMask attribute"):

        class Shadowing(BitMask):
            bits = [BitDef(declared, 0, "A bit")]


def test_bit_names_cannot_replace_the_class_own_attributes():
    """A bit with the name of a method in the class body is refused."""
    with pytest.raises(BitMaskCodingError, match="class body"):

        class Shadowing(BitMask):
            bits = [BitDef("bad_pixels", 0, "A bit")]

            def bad_pixels(self):
                return self.flagged()


def test_definition_cannot_be_changed_after_declaration():
    """
    bits, prefix and the bit attributes are fixed once the class exists.

    Changing them would bypass the checks made at declaration, and would
    reinterpret every mask built from the class.
    """
    with pytest.raises(TypeError):
        ExampleBitMask.bits["NEW"] = "A new bit"
    with pytest.raises(AttributeError, match="cannot be reassigned"):
        ExampleBitMask.bits = []
    with pytest.raises(AttributeError, match="cannot be reassigned"):
        ExampleBitMask.prefix = "OTHER"
    with pytest.raises(AttributeError, match="cannot be reassigned"):
        ExampleBitMask.CR = 2
    with pytest.raises(AttributeError, match="cannot be deleted"):
        del ExampleBitMask.CR
    assert ExampleBitMask.CR == BitSelector(ExampleBitMask, "CR"), (
        "A refused assignment still changed the bit attribute"
    )


def test_inherited_bit_attributes_are_locked():
    """A subclass's inherited bits are locked as well as its own."""

    class Extended(ExampleBitMask):
        bits = [*ExampleBitMask.bits.values(), BitDef("EXTRA", 4, "A further bit")]

    with pytest.raises(AttributeError, match="cannot be reassigned"):
        Extended.CR = 2
    assert Extended.bit("EXTRA") == 4, "The extra bit was not added after the others"
    assert Extended.CR.bitmask is Extended, (
        "An inherited bit selected the parent's bits"
    )


def test_bits_a_subclass_does_not_declare_are_not_its_attributes():
    """A subclass that declares fewer bits does not have the others."""

    class Reduced(ExampleBitMask):
        bits = [BitDef("NODATA", 0, "Pixel has no data")]

    with pytest.raises(AttributeError, match="no bit"):
        Reduced.CR


def test_bits_are_discoverable():
    """Each bit is a documented attribute, so dir() and help() show it."""
    assert "CR" in dir(ExampleBitMask), "A bit is missing from dir()"
    assert ExampleBitMask.__dict__["CR"].__doc__ == (
        ExampleBitMask.bits["CR"].description
    ), "A bit attribute's docstring is not the bit's description"


# ----------------------------------------------------------------------
# Integer types
# ----------------------------------------------------------------------
def test_minimum_dtype_is_unsigned_by_default():
    """Unsigned types are the default; signed ones are asked for."""
    assert ExampleBitMask.minimum_dtype() == np.uint8, (
        "A four-bit mask should use uint8"
    )
    assert ExampleBitMask.minimum_dtype(signed=True) == np.int8, (
        "A signed four-bit mask should use int8, which FITS can store"
    )


@pytest.mark.parametrize(
    ("nbits", "signed", "unsigned"),
    [
        (1, np.int8, np.uint8),
        (7, np.int8, np.uint8),
        (8, np.int16, np.uint8),
        (9, np.int16, np.uint16),
        (15, np.int16, np.uint16),
        (16, np.int32, np.uint16),
        (17, np.int32, np.uint32),
        (31, np.int32, np.uint32),
        (32, np.int64, np.uint32),
        (33, np.int64, np.uint64),
        (64, np.int64, np.uint64),
    ],
)
def test_minimum_dtype_at_each_boundary(nbits, signed, unsigned):
    """
    Each type is used up to the number of bits it holds, and no further.

    An unsigned type of n bits holds n bits.  A signed type keeps its sign
    bit free below 64 bits, so int8 holds 7, int16 15 and int32 31.
    """

    class Sized(BitMask):
        bits = [BitDef(f"B{i}", i, f"Bit {i}") for i in range(nbits)]

    assert Sized.minimum_dtype(signed=True) == signed, (
        f"{nbits} signed bits should use {signed.__name__}"
    )
    assert Sized.minimum_dtype() == unsigned, (
        f"{nbits} unsigned bits should use {unsigned.__name__}"
    )


@pytest.mark.parametrize("signed", [False, True])
@pytest.mark.parametrize("nbits", range(1, 65))
def test_minimum_dtype_holds_every_bit(nbits, signed):
    """
    For any number of bits, the minimum type can hold the highest one.

    Using a bit that does not fit in the value's type raises, so setting the
    highest bit in an array of the minimum type checks that it is wide
    enough.
    """

    class Sized(BitMask):
        bits = [BitDef(f"B{i}", i, f"Bit {i}") for i in range(nbits)]

    value = np.zeros(1, dtype=Sized.minimum_dtype(signed=signed))
    top = f"B{nbits - 1}"
    value = Sized.turn_on(value, top)
    assert Sized.flagged_bits(value[0]) == [top], (
        f"With {nbits} bits, the highest bit did not survive in {value.dtype}"
    )


@pytest.mark.parametrize("dtype", [np.int8, np.uint8, np.uint16, np.uint32, np.uint64])
def test_every_minimum_dtype_survives_a_fits_file(dtype, tmp_path):
    """FITS stores each type the masks use, int8 and the unsigned types included."""
    f = tmp_path / "mask.fits"
    values = np.array([0, 1, np.iinfo(dtype).max], dtype=dtype)
    fits.PrimaryHDU(data=values).writeto(f)
    with fits.open(f) as hdu:
        assert hdu[0].data.dtype == dtype, (
            f"{np.dtype(dtype)} did not read back as itself"
        )
        assert_array_equal(
            hdu[0].data,
            values,
            err_msg=f"{np.dtype(dtype)} values changed in a FITS file",
        )


# ----------------------------------------------------------------------
# Operations on raw values
# ----------------------------------------------------------------------
def test_turn_on_off_and_toggle():
    """Bits can be set, cleared and inverted, preserving the dtype."""
    value = np.zeros(4, dtype=np.int16)
    value = ExampleBitMask.turn_on(value, "CR")
    assert_array_equal(value, 2, err_msg="Setting bit 1 did not give a value of 2")
    assert value.dtype == np.int16, "Setting a bit changed the array dtype"

    value = ExampleBitMask.turn_on(value, ["NODATA", "LOWSNR"])
    assert_array_equal(
        value, 1 + 2 + 8, err_msg="Setting several bits at once gave the wrong value"
    )

    value = ExampleBitMask.turn_off(value, "CR")
    assert_array_equal(value, 1 + 8, err_msg="Clearing a bit gave the wrong value")

    value = ExampleBitMask.toggle(value, "CR")
    assert_array_equal(value, 1 + 2 + 8, err_msg="Toggling an unset bit did not set it")


def test_class_operations_do_not_change_their_input():
    """The class forms return new values and leave the input alone."""
    value = np.array([0, 1, 2], dtype=np.uint8)
    ExampleBitMask.turn_on(value, "LOWSNR")
    ExampleBitMask.consolidate(value, "NODATA", "LOWSNR")
    assert_array_equal(value, [0, 1, 2], err_msg="A class operation changed its input")


def test_operations_on_python_integers():
    """A single Python integer works and stays a Python integer."""
    assert ExampleBitMask.turn_on(0, "CR") == 2, "Setting a bit of an int failed"
    assert ExampleBitMask.flagged(2, flag="CR") is True, (
        "Testing an int did not give a bool"
    )
    assert ExampleBitMask.flagged(0) is False, (
        "An unflagged int was reported as flagged"
    )


def test_array_like_values_are_accepted():
    """Anything np.asarray turns into integers can be given as values."""
    assert_array_equal(
        ExampleBitMask.flagged([0, 2, 3], flag="CR"),
        [False, True, True],
        err_msg="A list of values was not accepted",
    )
    assert_array_equal(
        ExampleBitMask.turn_on((0, 1), "CR"),
        [2, 3],
        err_msg="A tuple of values was not accepted",
    )


@pytest.mark.parametrize(
    "values", [np.zeros(3, dtype=float), [0.5, 1.0], True, np.array([True])]
)
def test_non_integer_values_are_rejected(values):
    """Mask operations on floats or booleans are an error."""
    with pytest.raises(BitMaskError, match="integer"):
        ExampleBitMask.flagged(values, flag="CR")


def test_flagged_with_selectors():
    """flagged supports any-of, without, and none-of selections."""
    B = ExampleBitMask
    value = np.array([0, 1, 2, 3], dtype=np.int16)  # none, NODATA, CR, both
    assert_array_equal(
        B.flagged(value),
        [False, True, True, True],
        err_msg='Flagging with no bits named did not report "flagged at all"',
    )
    assert_array_equal(
        B.flagged(value, flag="CR"),
        [False, False, True, True],
        err_msg="Flagging a single bit gave the wrong result",
    )
    assert_array_equal(
        B.flagged(value, flag=B.any_of().without(B.NODATA)),
        [False, False, True, True],
        err_msg="without did not remove a bit from those tested",
    )
    assert_array_equal(
        B.flagged(value, flag=B.any_of(B.NODATA).none_of(B.CR)),
        [False, True, False, False],
        err_msg="none_of did not reject values carrying the bit",
    )


def test_one_pass_flagged_matches_every_selection():
    """
    The two-integer test matches the definition for every value and selection.

    Over all values of the seven-bit mask, and every pair of an any-of set and
    a none-of set drawn from a few bits, flagged agrees with testing each bit
    one at a time; a pair that can select nothing is refused.
    """
    B = ImageBitMask
    values = np.arange(128, dtype=np.uint8)
    names = ["NODATA", "SATURATED", "COSMICRAY", "USER"]
    subsets = [
        list(c) for n in range(len(names) + 1) for c in itertools.combinations(names, n)
    ]
    for any_of, none_of in itertools.product(subsets, subsets):
        if set(any_of) <= set(none_of):
            with pytest.raises(BitMaskError, match="selects nothing"):
                BitSelector(B, any_of=any_of, none_of=none_of)
            continue
        selector = BitSelector(B, any_of=any_of, none_of=none_of)
        expected = np.array(
            [
                any((v >> B.bit(a)) & 1 for a in any_of)
                and not any((v >> B.bit(n)) & 1 for n in none_of)
                for v in values
            ]
        )
        assert_array_equal(
            B.flagged(values, flag=selector),
            expected,
            err_msg=f"flagged disagreed with the definition for {selector!r}",
        )


def test_flagged_bits_and_unpack():
    """The set bits of a value can be named, and unpacked to boolean arrays."""
    assert ExampleBitMask.flagged_bits(np.int16(1 + 8)) == ["NODATA", "LOWSNR"], (
        "Set bits were not reported in bit order"
    )
    assert ExampleBitMask.flagged_bits(np.int16(0)) == [], (
        "An unflagged value should report no bits"
    )
    with pytest.raises(BitMaskError, match="single integer"):
        ExampleBitMask.flagged_bits(np.zeros(3, dtype=int))

    value = np.array([0, 1, 2], dtype=np.int16)
    unpacked = ExampleBitMask.unpack(value, flag=["NODATA", "CR"])
    assert len(unpacked) == 2, "unpack did not return one array per requested bit"
    assert_array_equal(
        unpacked[0], [False, True, False], err_msg="First unpacked bit is wrong"
    )


@pytest.mark.parametrize("signed", [False, True])
def test_bit_63_can_be_set_tested_and_cleared(signed):
    """
    Bit 63 works like any other bit, in a signed or an unsigned mask.

    As a Python int, bit 63 is 2**63, which does not fit in int64; it must be
    built in the mask's own type, where it is the sign bit.
    """
    dtype = Full64BitMask.minimum_dtype(signed=signed)
    assert dtype == (np.int64 if signed else np.uint64), (
        "A 64-bit mask should use a 64-bit integer type"
    )
    value = np.zeros(3, dtype=dtype)

    value = Full64BitMask.turn_on(value, ["B0", "B63"])
    assert value.dtype == dtype, "Setting bit 63 changed the array dtype"
    assert np.all(Full64BitMask.flagged(value, flag="B63")), (
        "Bit 63 did not read as set"
    )
    assert np.all(Full64BitMask.flagged(value, flag="B0")), (
        "Setting bit 63 disturbed the other bits"
    )
    assert Full64BitMask.flagged_bits(value[0]) == ["B0", "B63"], (
        "The set bits, including bit 63, were not all reported"
    )

    value = Full64BitMask.turn_off(value, "B63")
    assert not np.any(Full64BitMask.flagged(value, flag="B63")), (
        "Bit 63 was not cleared"
    )
    assert_array_equal(value, 1, err_msg="Clearing bit 63 disturbed the other bits")

    value = Full64BitMask.toggle(value, "B63")
    assert np.all(Full64BitMask.flagged(value, flag="B63")), (
        "Toggling an unset bit 63 did not set it"
    )


def test_flagged_bits_reports_a_negative_value():
    """
    A negative value has bits set; in a signed mask, the sign bit at least.

    Treating every value <= 0 as unflagged would hide the bits of any value
    with the sign bit set.
    """
    assert Full64BitMask.flagged_bits(np.int64(-1)) == Full64BitMask.keys(), (
        "A value with every bit set (-1 in int64) did not report every bit"
    )
    sign_only = np.iinfo(np.int64).min
    assert Full64BitMask.flagged_bits(np.int64(sign_only)) == ["B63"], (
        "A value with only the sign bit set did not report bit 63"
    )
    assert Full64BitMask.flagged_bits(-1) == Full64BitMask.keys(), (
        "A negative Python int did not report its bits"
    )


def test_type_too_narrow_for_a_bit_is_rejected():
    """
    A bit beyond the width of the value's type is an error, not a silent miss.

    Shifting past the width of a numpy integer gives zero without complaint,
    so the bit would read as never set and could never be set.
    """

    class TenBitMask(BitMask):
        bits = [BitDef(f"B{i}", i, f"Bit {i}") for i in range(10)]

    value = np.zeros(3, dtype=np.uint8)
    with pytest.raises(BitMaskError, match="does not fit"):
        TenBitMask.turn_on(value, "B9")
    with pytest.raises(BitMaskError, match="does not fit"):
        TenBitMask.flagged(value, flag="B9")
    assert_array_equal(
        TenBitMask.turn_on(value, "B7"),
        128,
        err_msg="A bit that does fit in the type should still be usable",
    )


def test_consolidate():
    """Several bits can be collapsed into one."""
    value = np.array([0, 1, 2, 0], dtype=np.int16)
    value = ExampleBitMask.consolidate(value, ["NODATA", "CR"], "LOWSNR")
    assert_array_equal(
        ExampleBitMask.flagged(value, flag="LOWSNR"),
        [False, True, True, False],
        err_msg="Consolidation did not set the target bit exactly where a source bit "
        "was set",
    )


@pytest.mark.parametrize(
    "selector",
    [
        ExampleBitMask.any_of(ExampleBitMask.CR).none_of(ExampleBitMask.NODATA),
        ExampleBitMask.all_of("CR", "NODATA"),
        ExampleBitMask.odd_of("CR", "NODATA"),
    ],
)
def test_writing_methods_refuse_a_selection_that_is_not_a_set(selector):
    """
    A none-of part, all_of or odd_of says which elements to test, not which
    bits to change.
    """
    B = ExampleBitMask
    with pytest.raises(BitMaskError, match="not a set of bit names"):
        B.turn_on(np.zeros(2, dtype=np.uint8), selector)
    with pytest.raises(BitMaskError, match="not a set of bit names"):
        B.unpack(np.zeros(2, dtype=np.uint8), flag=selector)
    with pytest.raises(TypeError, match="no single value"):
        int(selector)


def test_writing_methods_need_a_flag():
    """Setting bits needs the bits named."""
    B = ExampleBitMask
    with pytest.raises(BitMaskError, match="Name the bits"):
        B.turn_on(np.zeros(2, dtype=np.uint8), None)


# ----------------------------------------------------------------------
# Selectors
# ----------------------------------------------------------------------
def test_bit_attribute_on_the_class_is_a_selector():
    """ImageBitMask.SATURATED is a selector for one bit, not an integer."""
    B = ImageBitMask
    assert isinstance(B.SATURATED, BitSelector), (
        "A class bit attribute is not a selector"
    )
    assert repr(B.SATURATED) == "<ImageBitMask.SATURATED: 0b1000>", (
        "A one-bit selector's repr does not show its name and bit"
    )
    assert int(B.SATURATED) == 8, "int() of a selector is not its bit's value"
    with pytest.raises(TypeError):
        bin(B.SATURATED)


def test_selector_repr():
    """The repr names the bits and shows their values, in bit order."""
    B = ImageBitMask
    assert (
        repr(B.COSMICRAY | B.SATURATED) == "<ImageBitMask.SATURATED|COSMICRAY: 0b11000>"
    ), "A joined selector's repr is not in bit order"
    assert repr(B.any_of(B.SATURATED).none_of(B.COSMICRAY)) == (
        "<ImageBitMask.SATURATED: 0b1000, none of COSMICRAY: 0b10000>"
    ), "A selector with a none-of part does not show both parts"
    assert repr(B.any_of(B.all_of(B.SATURATED, B.COSMICRAY), B.BPM)) == (
        "<ImageBitMask: BPM | (SATURATED & COSMICRAY)>"
    ), "A nested selector's repr does not give its string"


@pytest.mark.parametrize(
    "operation",
    [
        lambda raw, s: raw == s,
        lambda raw, s: raw != s,
        lambda raw, s: s == raw,
        lambda raw, s: raw & s,
        lambda raw, s: s & raw,
        lambda raw, s: raw | s,
        lambda raw, s: s | raw,
        lambda raw, s: raw ^ s,
        lambda raw, s: s == 8,
        lambda raw, s: 8 | s,
    ],
)
def test_selectors_are_not_compared_or_combined_with_values(operation):
    """
    Comparing or combining a selector with raw values raises.

    Testing a mask value for equality with a bit silently misses elements
    with other bits set, which is the mistake the selector exists to prevent.
    """
    raw = np.array([0, 8, 24], dtype=np.uint8)
    with pytest.raises(TypeError, match="BitSelector"):
        operation(raw, ImageBitMask.SATURATED)


def test_selector_equality_and_hashing():
    """Selectors are equal when class and both sets match, and are hashable."""
    B = ImageBitMask
    assert B.SATURATED | B.COSMICRAY == B.any_of(B.SATURATED, B.COSMICRAY), (
        "| and any_of gave different selectors"
    )
    assert B.any_of("SATURATED") != B.any_of("SATURATED").none_of("USER"), (
        "Selectors differing in their none-of part compared equal"
    )
    assert B.SATURATED != "SATURATED", "A selector compared equal to a string"
    assert ImageBitMask.NODATA != OtherBitMask.NODATA, (
        "Selectors of different classes compared equal"
    )
    assert len({B.SATURATED, B.any_of("SATURATED")}) == 1, (
        "Equal selectors did not hash equally"
    )


def test_selector_pickles():
    """A selector pickles by its class and names."""
    selector = ImageBitMask.any_of(ImageBitMask.SATURATED).none_of("USER")
    assert pickle.loads(pickle.dumps(selector)) == selector, (
        "A selector did not survive pickling"
    )


def test_selector_misuse_raises():
    """
    Combining across classes raises BitMaskError, as it does for masks.
    """
    B = ImageBitMask
    with pytest.raises(BitMaskError, match="different bit definitions"):
        B.NODATA | OtherBitMask.NODATA
    with pytest.raises(BitMaskError, match="different bit definitions"):
        B.all_of(B.NODATA, OtherBitMask.NODATA)
    with pytest.raises(TypeError, match="no single value"):
        int(B.any_of(B.SATURATED).none_of(B.USER))
    with pytest.raises(BitMaskError, match="different bit definitions"):
        B.flagged(np.zeros(2, dtype=np.uint8), flag=OtherBitMask.NODATA)
    with pytest.raises(BitMaskError, match="Unrecognized"):
        B.any_of("HOT")


def test_selector_constructor_matches_class_methods():
    """
    The constructor builds the selectors the class methods do, from one of
    any_of, all_of and odd_of, with an optional none_of part.
    """
    B = ImageBitMask
    pairs = [
        (BitSelector(B, "SATURATED"), B.SATURATED),
        (BitSelector(B, any_of=["SATURATED", B.USER]), B.any_of(B.SATURATED, B.USER)),
        (
            BitSelector(B, all_of=["SATURATED", "COSMICRAY"]),
            B.all_of(B.SATURATED, B.COSMICRAY),
        ),
        (
            BitSelector(B, odd_of=[B.SATURATED, B.COSMICRAY], none_of="NODATA"),
            B.odd_of(B.SATURATED, B.COSMICRAY).none_of(B.NODATA),
        ),
    ]
    for built, expected in pairs:
        assert built == expected, (
            f"BitSelector gave {built!r}, where the class methods give {expected!r}"
        )
    with pytest.raises(BitMaskError, match="only one of any_of, all_of and odd_of"):
        BitSelector(B, any_of="NODATA", all_of=["SATURATED", "COSMICRAY"])
    with pytest.raises(BitMaskError, match="tests no bits"):
        BitSelector(B, none_of="NODATA")
    with pytest.raises(BitMaskError, match="at least two"):
        BitSelector(B, all_of="SATURATED")
    with pytest.raises(TypeError, match="positional"):
        BitSelector(B, "SATURATED", "NODATA")


def _set_other_array(mask):
    mask.array = OtherBitMask(np.array([1, 0], dtype=np.uint8))


def _assign_other_mask(mask):
    mask[0:1] = OtherBitMask(np.array([1], dtype=np.uint8))


@pytest.mark.parametrize(
    "use_other_class",
    [
        lambda mask: ImageBitMask.NODATA | OtherBitMask.NODATA,
        lambda mask: ImageBitMask.any_of(OtherBitMask.NODATA),
        lambda mask: ImageBitMask.all_of(ImageBitMask.NODATA, OtherBitMask.NODATA),
        lambda mask: ImageBitMask.any_of("NODATA").none_of(OtherBitMask.NODATA),
        lambda mask: mask.flagged(flag=OtherBitMask.NODATA),
        lambda mask: mask.turn_on(OtherBitMask.NODATA),
        lambda mask: ImageBitMask.flagged(OtherBitMask(shape=2)),
        lambda mask: mask | OtherBitMask(shape=2),
        _set_other_array,
        _assign_other_mask,
    ],
)
def test_other_class_is_refused_the_same_way(use_other_class):
    """
    Every use of a mask or selector of another class raises the same error.
    """
    mask = ImageBitMask(np.zeros(2, dtype=np.uint8))
    with pytest.raises(BitMaskError, match="are different bit definitions"):
        use_other_class(mask)


def test_from_value():
    """A raw integer gives a selector for its bits, refusing undeclared ones."""
    B = ImageBitMask
    assert B.from_value(24) == B.SATURATED | B.COSMICRAY, (
        "from_value read the wrong bits"
    )
    with pytest.raises(BitMaskError, match="no bits set"):
        B.from_value(0)
    with pytest.raises(BitMaskError, match="does not declare"):
        B.from_value(128)
    with pytest.raises(BitMaskError, match="negative"):
        B.from_value(-1)
    assert Full64BitMask.from_value(np.int64(-1)) == Full64BitMask.any_of(
        Full64BitMask.all_keys()
    ), "A negative int64 was not read as its bits"


# ----------------------------------------------------------------------
# Nested selectors and selection strings
# ----------------------------------------------------------------------
IMAGE_VALUES = np.arange(128, dtype=np.uint8)


def _plane(name):
    """Return where a bit of ImageBitMask is set in IMAGE_VALUES."""
    return ((IMAGE_VALUES >> ImageBitMask.bit(name)) & 1).astype(bool)


def test_all_of_and_odd_of():
    """all_of needs every term true; odd_of an odd number, as bitwise ^ does."""
    B = ImageBitMask
    sat, cr, bpm = _plane("SATURATED"), _plane("COSMICRAY"), _plane("BPM")
    assert_array_equal(
        B.flagged(IMAGE_VALUES, flag=B.all_of(B.SATURATED, B.COSMICRAY)),
        sat & cr,
        err_msg="all_of did not select elements with both bits set",
    )
    assert_array_equal(
        B.flagged(IMAGE_VALUES, flag=B.all_of(["SATURATED", "COSMICRAY"])),
        sat & cr,
        err_msg="A list given to all_of was not flattened into its terms",
    )
    assert_array_equal(
        B.flagged(IMAGE_VALUES, flag=B.odd_of(B.SATURATED, B.COSMICRAY)),
        sat ^ cr,
        err_msg="odd_of of two bits did not select elements with exactly one set",
    )
    assert_array_equal(
        B.flagged(IMAGE_VALUES, flag=B.odd_of("SATURATED", "COSMICRAY", "BPM")),
        sat ^ cr ^ bpm,
        err_msg="odd_of of three bits is not their bitwise ^",
    )


B = ImageBitMask


@pytest.mark.parametrize(
    ("selector", "expected"),
    [
        (
            B.any_of(B.all_of("SATURATED", "COSMICRAY"), "BPM"),
            (_plane("SATURATED") & _plane("COSMICRAY")) | _plane("BPM"),
        ),
        (
            B.all_of(B.SATURATED | B.BPM, "COSMICRAY"),
            (_plane("SATURATED") | _plane("BPM")) & _plane("COSMICRAY"),
        ),
        (
            B.odd_of("SATURATED", "COSMICRAY").none_of("USER"),
            (_plane("SATURATED") ^ _plane("COSMICRAY")) & ~_plane("USER"),
        ),
        (
            B.SATURATED.none_of(B.all_of("COSMICRAY", "BPM")),
            _plane("SATURATED") & ~(_plane("COSMICRAY") & _plane("BPM")),
        ),
        (
            B.SATURATED.none_of("COSMICRAY") | B.BPM,
            (_plane("SATURATED") & ~_plane("COSMICRAY")) | _plane("BPM"),
        ),
        (
            B.any_of().without("USER").none_of("NODATA"),
            (IMAGE_VALUES & 0b0111111 != 0) & ~_plane("NODATA"),
        ),
    ],
)
def test_nested_selectors(selector, expected):
    """A selector used as a term is a sub-expression, in arrays and scalars."""
    assert_array_equal(
        ImageBitMask.flagged(IMAGE_VALUES, flag=selector),
        expected,
        err_msg=f"{selector} selected the wrong elements",
    )
    assert_array_equal(
        ImageBitMask.flagged(IMAGE_VALUES, flag=selector, invert=True),
        ~expected,
        err_msg=f"{selector} with invert selected the wrong elements",
    )
    scalars = [ImageBitMask.flagged(int(v), flag=selector) for v in IMAGE_VALUES]
    assert_array_equal(
        scalars, expected, err_msg=f"{selector} gave the wrong scalar results"
    )
    assert pickle.loads(pickle.dumps(selector)) == selector, (
        f"{selector} did not survive pickling"
    )


def test_nested_selectors_are_normalized():
    """Selectors are put in a canonical form, so equal structures are equal."""
    B = ImageBitMask
    assert B.any_of(B.SATURATED | B.BPM, "USER") == B.any_of(
        "SATURATED", "BPM", "USER"
    ), "A nested any_of was not flattened"
    assert B.all_of(B.all_of("SATURATED", "BPM"), "USER") == B.all_of(
        "SATURATED", "BPM", "USER"
    ), "A nested all_of was not flattened"
    assert B.odd_of("COSMICRAY", "SATURATED") == B.odd_of("SATURATED", "COSMICRAY"), (
        "The order of the terms changed the selector"
    )
    assert B.any_of(B.all_of("SATURATED", "BPM")) == B.all_of("SATURATED", "BPM"), (
        "any_of of a single selector is not that selector"
    )
    assert B.SATURATED.none_of("COSMICRAY").none_of("USER") == B.SATURATED.none_of(
        B.COSMICRAY | B.USER
    ), "Repeated none_of is not one none_of of all the terms"
    assert B.all_of("SATURATED", B.BPM | B.USER) != B.any_of(
        B.all_of("SATURATED", "BPM"), B.all_of("SATURATED", "USER")
    ), "Equality should compare structure, not the elements selected"
    assert len({B.all_of("SATURATED", "BPM"), B.all_of("BPM", "SATURATED")}) == 1, (
        "Equal nested selectors did not hash equally"
    )


@pytest.mark.parametrize(
    ("build", "match"),
    [
        (lambda B: B.all_of("SATURATED"), "at least two different terms"),
        (
            lambda B: B.all_of(B.SATURATED | B.COSMICRAY),
            r"list them: all_of\('SATURATED', 'COSMICRAY'\)",
        ),
        (lambda B: B.odd_of(), "at least two terms"),
        (lambda B: B.all_of("SATURATED", "SATURATED"), "more than once in all_of"),
        (lambda B: B.odd_of("SATURATED", "BPM", "SATURATED"), "Repeated terms cancel"),
        (lambda B: B.SATURATED.none_of(B.SATURATED), "selects nothing"),
        (lambda B: B.SATURATED.none_of(B.any_of()), "selects nothing"),
        (lambda B: B.any_of(B.USER).without(B.USER), "tests no bits"),
        (BitSelector, "tests no bits"),
        (lambda B: B.all_of("SATURATED", "BPM").none_of("BPM"), "selects nothing"),
        (
            lambda B: B.any_of("USER", B.SATURATED.none_of("SATURATED")),
            "selects nothing",
        ),
        (lambda B: B.all_of("SATURATED", "BPM").without("BPM"), "set of bit names"),
        (
            lambda B: B.SATURATED.without(B.all_of("SATURATED", "BPM")),
            "not a set of bit names",
        ),
    ],
)
def test_selections_that_are_refused(build, match):
    """Malformed selections, and those that select nothing, raise."""
    with pytest.raises(BitMaskError, match=match):
        build(ImageBitMask)


def test_selects_nothing_is_proven_for_wide_classes():
    """
    Bits a selector rejects directly are left out of the proof, so a wide
    class is still checked when few other bits are involved.
    """
    B = Full64BitMask
    with pytest.raises(BitMaskError, match="selects nothing"):
        B.parse("(B0 & B1) &! *")
    assert str(B.parse("(B0 & B1) | (* - B0)")).startswith("B1 | B2 | "), (
        "A nested selection over 64 bits was not accepted"
    )


def _bit_of(values, position):
    """Return where a bit is set in int64 values, read as their 64 bits."""
    return ((values.view(np.uint64) >> np.uint64(position)) & np.uint64(1)) == 1


# Every combination of bits 0, 1, 62 and 63, as int64 values: those with bit
# 63 set are negative.
INT64_VALUES = np.array(
    [
        sum(1 << b for b, on in zip((0, 1, 62, 63), c) if on)
        for c in itertools.product([0, 1], repeat=4)
    ],
    dtype=np.uint64,
).view(np.int64)


@pytest.mark.parametrize(
    ("spec", "expected"),
    [
        ("B63 & B0", lambda b: b(63) & b(0)),
        ("B63 ^ B62 ^ B0", lambda b: b(63) ^ b(62) ^ b(0)),
        ("(B63 | B1) &! (B0 & B62)", lambda b: (b(63) | b(1)) & ~(b(0) & b(62))),
        ("(B63 & B62) | (B0 ^ B1)", lambda b: (b(63) & b(62)) | (b(0) ^ b(1))),
        ("B63 &! (B62 ^ B0)", lambda b: b(63) & ~(b(62) ^ b(0))),
        ("* - B63", lambda b: b(0) | b(1) | b(62)),
        ("* &! B63", lambda b: (b(0) | b(1) | b(62)) & ~b(63)),
    ],
)
def test_nested_selectors_on_the_sign_bit(spec, expected):
    """
    Nested selectors read bit 63 of int64 values, the sign bit, like any
    other bit, and agree with the same values read as uint64.
    """
    B = Full64BitMask
    selector = B.parse(spec)
    want = expected(lambda position: _bit_of(INT64_VALUES, position))
    assert_array_equal(
        B.flagged(INT64_VALUES, flag=selector),
        want,
        err_msg=f"{spec} disagreed with the bits of int64 values",
    )
    assert_array_equal(
        B.flagged(INT64_VALUES.view(np.uint64), flag=selector),
        want,
        err_msg=f"{spec} disagreed between int64 and uint64 values",
    )


def _pairs(count):
    """Return a selection string of pairs of bits, (B0 & B1) | (B2 & B3) | ..."""
    return " | ".join(f"(B{2 * i} & B{2 * i + 1})" for i in range(count))


def test_selects_nothing_is_not_checked_past_16_bits():
    """
    The check that a selection can select something tries every combination
    of at most 16 bits; past that, a selection is accepted unchecked, even
    one that selects nothing.
    """
    B = Full64BitMask
    with pytest.raises(BitMaskError, match="selects nothing"):
        B.parse(f"(B0 & B1) &! ({_pairs(8)})")
    unchecked = B.parse(f"(B0 & B1) &! ({_pairs(9)})")
    values = np.array([0, 3, -1, np.iinfo(np.int64).max], dtype=np.int64)
    assert_array_equal(
        B.flagged(values, flag=unchecked),
        np.zeros(4, dtype=bool),
        err_msg="A selection over 18 bits that selects nothing selected something",
    )


@pytest.mark.parametrize(
    ("spec", "build"),
    [
        ("SATURATED", lambda B: B.SATURATED),
        ("((SATURATED))", lambda B: B.SATURATED),
        (" SATURATED|COSMICRAY ", lambda B: B.SATURATED | B.COSMICRAY),
        ("*", lambda B: B.any_of()),
        ("SATURATED & COSMICRAY", lambda B: B.all_of("SATURATED", "COSMICRAY")),
        (
            "SATURATED ^ COSMICRAY ^ BPM",
            lambda B: B.odd_of("SATURATED", "COSMICRAY", "BPM"),
        ),
        (
            "SATURATED &! COSMICRAY &! USER",
            lambda B: B.SATURATED.none_of("COSMICRAY", "USER"),
        ),
        ("* - USER - NODATA", lambda B: B.any_of().without("USER", "NODATA")),
        ("* - (USER | NODATA)", lambda B: B.any_of().without("USER", "NODATA")),
        (
            "(SATURATED | BPM) &! (COSMICRAY | USER)",
            lambda B: B.any_of("SATURATED", "BPM").none_of(["COSMICRAY", "USER"]),
        ),
        (
            "(* - USER) &! COSMICRAY",
            lambda B: B.any_of().without("USER").none_of("COSMICRAY"),
        ),
        (
            "(SATURATED & COSMICRAY) | BPM",
            lambda B: B.any_of(B.all_of("SATURATED", "COSMICRAY"), "BPM"),
        ),
        (
            "(SATURATED | BPM) & COSMICRAY",
            lambda B: B.all_of(B.SATURATED | B.BPM, "COSMICRAY"),
        ),
        (
            "SATURATED &! (COSMICRAY & BPM)",
            lambda B: B.SATURATED.none_of(B.all_of("COSMICRAY", "BPM")),
        ),
        (
            "(SATURATED &! COSMICRAY) | BPM",
            lambda B: B.any_of(B.SATURATED.none_of("COSMICRAY"), "BPM"),
        ),
    ],
)
def test_parse(spec, build):
    """parse() builds the selector the equivalent methods build."""
    B = ImageBitMask
    selector = B.parse(spec)
    assert selector == build(B), f"parse({spec!r}) is wrong"
    assert B.parse(str(selector)) == selector, f"str() of {spec!r} did not round-trip"


def test_parse_names_retired_bits():
    """Retired bits can be named, and * includes them."""
    B = ExampleBitMask
    assert B.parse("OLDFLAG") == B.OLDFLAG, "A retired bit could not be named"
    assert B.parse("* - OLDFLAG") == B.any_of(B.keys()), (
        "* did not include the retired bit"
    )


@pytest.mark.parametrize(
    ("spec", "canonical"),
    [
        ("COSMICRAY | SATURATED", "SATURATED | COSMICRAY"),
        ("SATURATED &! COSMICRAY &! USER", "SATURATED &! (COSMICRAY | USER)"),
        ("BPM | (COSMICRAY & SATURATED)", "BPM | (SATURATED & COSMICRAY)"),
        ("(SATURATED & COSMICRAY) | BPM", "BPM | (SATURATED & COSMICRAY)"),
        ("(SATURATED | BPM) &! COSMICRAY", "(BPM | SATURATED) &! COSMICRAY"),
        ("* - USER", "NODATA | BPM | MINCOUNTS | SATURATED | COSMICRAY | NOTFINITE"),
    ],
)
def test_selector_str_is_canonical(spec, canonical):
    """str() writes names in bit order, before parts, with one none-of part."""
    assert str(ImageBitMask.parse(spec)) == canonical, (
        f"str() of {spec!r} is not canonical"
    )


@pytest.mark.parametrize(
    ("spec", "match"),
    [
        ("SATURATED | BPM & USER", "mixed without parentheses"),
        ("SATURATED &! COSMICRAY | BPM", "mixed without parentheses"),
        ("* - USER | BPM", "mixed without parentheses"),
        ("(SATURATED & BPM) - BPM", "removes bits from a set of bit names"),
        ("SATURATED - (BPM &! USER)", "not a set of bit names"),
        ("SATURATED & SATURATED", "more than once"),
        ("SATURATED &! *", "selects nothing"),
        ("SATURATED & ! COSMICRAY", r"Did you mean '&!' \(no space\)"),
        ("SATURATED ! COSMICRAY", r"Did you mean '&!' \(no space\)"),
        ("~SATURATED", "no unary operators"),
        ("SATURATED &~ BPM", "no unary operators"),
        ("SATURATED, COSMICRAY", r"Join bit names with '\|'"),
        ("SATURATED + COSMICRAY", r"Join bit names with '\|'"),
        ("SATURATED | 16", "by name, not by value"),
        ("0x10", "by name, not by value"),
        ("saturated", "Unrecognized bits"),
        ("SATURATED COSMICRAY", "operator is needed"),
        ("SATURATED |", "it ends where"),
        ("(SATURATED", "never closed"),
        ("SATURATED)", "no matching"),
        ("()", "appears where"),
        ("", "check that it was quoted"),
        ("  ", "check that it was quoted"),
        (12, "given as a string"),
    ],
)
def test_parse_rejects(spec, match):
    """parse() refuses malformed strings, with a hint at the likely mistake."""
    with pytest.raises(BitMaskError, match=match):
        ImageBitMask.parse(spec)


def _random_selection(rng, depth):
    """
    Return a random selection string over the bits of ImageBitMask, and where
    numpy's logical operators on the bit planes say it is met.
    """
    if depth == 0 or rng.random() < 0.3:
        name = str(rng.choice(ImageBitMask.keys()))
        return name, _plane(name)
    operation = str(rng.choice(["|", "&", "^", "&!"]))
    parts = [_random_selection(rng, depth - 1) for _ in range(rng.integers(2, 4))]
    arrays = [array for _, array in parts]
    if operation == "&!":
        expected = arrays[0] & ~np.logical_or.reduce(arrays[1:])
    else:
        combine = {"|": np.logical_or, "&": np.logical_and, "^": np.logical_xor}
        expected = combine[operation].reduce(arrays)
    return "(" + f" {operation} ".join(text for text, _ in parts) + ")", expected


def test_parse_agrees_with_pixel_logic():
    """
    A string selects what its expression gives on the bit planes.

    For random strings, every accepted one selects exactly the elements that
    numpy's logical operators on the planes select, and parses back from its
    str(); a refused one is refused for one of the documented reasons.
    """
    rng = np.random.default_rng(seed=20261217)
    accepted = 0
    for _ in range(500):
        spec, expected = _random_selection(rng, 3)
        try:
            selector = ImageBitMask.parse(spec)
        except BitMaskError as error:
            assert any(
                reason in str(error)
                for reason in ("selects nothing", "more than once", "two different")
            ), f"{spec!r} was refused for an unexpected reason: {error}"
            continue
        accepted += 1
        assert_array_equal(
            ImageBitMask.flagged(IMAGE_VALUES, flag=selector),
            expected,
            err_msg=f"{spec!r} selected the wrong elements",
        )
        assert ImageBitMask.parse(str(selector)) == selector, (
            f"str() of {spec!r} did not round-trip"
        )
    assert accepted > 250, f"Only {accepted} of 500 random strings were accepted"


@pytest.mark.parametrize(
    "spec",
    [
        "SATURATED | COSMICRAY",
        "SATURATED & COSMICRAY",
        "(SATURATED | COSMICRAY) &! NODATA",
        "* - NODATA",
        "*",
        "SATURATED",
    ],
)
def test_flagged_reads_a_selection_string(spec):
    """A string given as flag to flagged() is read by parse()."""
    expected = ImageBitMask.flagged(IMAGE_VALUES, flag=ImageBitMask.parse(spec))
    assert_array_equal(
        ImageBitMask.flagged(IMAGE_VALUES, flag=spec),
        expected,
        err_msg=f"flagged() did not select what parse({spec!r}) selects",
    )
    mask = ImageBitMask(IMAGE_VALUES)
    assert_array_equal(
        mask.flagged(flag=spec, invert=True),
        ~expected,
        err_msg=f"The instance form did not read {spec!r} as a selection string",
    )


def test_consolidate_reads_a_selection_string():
    """The selection given to consolidate() may be a selection string."""
    spec = "(SATURATED | COSMICRAY) &! NODATA"
    out = ImageBitMask.consolidate(IMAGE_VALUES, spec, "USER")
    expected = ImageBitMask.consolidate(IMAGE_VALUES, ImageBitMask.parse(spec), "USER")
    assert_array_equal(
        out, expected, err_msg="consolidate() did not read the selection string"
    )


@pytest.mark.parametrize(
    ("spec", "match"),
    [
        ("4", r"Unrecognized bits for ImageBitMask: \['4'\]"),
        ("saturated", r"Unrecognized bits for ImageBitMask: \['saturated'\]"),
        ("SATURATED | HOT", "Cannot parse 'SATURATED | HOT'"),
        ("SATURATED | COSMICRAY & BPM", "mixed without parentheses"),
    ],
)
def test_flagged_refuses_bad_strings(spec, match):
    """A word that is not a bit is an unknown name; a bad string cannot be parsed."""
    with pytest.raises(BitMaskError, match=match):
        ImageBitMask.flagged(IMAGE_VALUES, flag=spec)


@pytest.mark.parametrize(
    "method",
    [
        lambda spec: ImageBitMask.turn_on(IMAGE_VALUES, spec),
        lambda spec: ImageBitMask.turn_off(IMAGE_VALUES, spec),
        lambda spec: ImageBitMask.toggle(IMAGE_VALUES, spec),
        lambda spec: ImageBitMask.unpack(IMAGE_VALUES, flag=spec),
        lambda spec: ImageBitMask.consolidate(IMAGE_VALUES, "NODATA", spec),
        lambda spec: ImageBitMask(IMAGE_VALUES.copy()).turn_on(spec),
    ],
)
def test_bits_to_change_are_not_a_selection_string(method):
    """
    The methods that change or unpack bits take names, not selection strings,
    and the error suggests the list of names to give instead.
    """
    with pytest.raises(
        BitMaskError,
        match=re.escape(
            "'SATURATED | COSMICRAY' is a selection string, which says which "
            "elements to test.  Give the bits to change or unpack as a bit name or "
            "a list of names, such as ['SATURATED', 'COSMICRAY']."
        ),
    ):
        method("SATURATED | COSMICRAY")
    with pytest.raises(BitMaskError, match=r"such as ImageBitMask\.keys\(\)"):
        method("*")


def test_bits_to_change_may_still_be_names_and_lists():
    """A name, a list of names and a set selector still name bits to change."""
    expected = ImageBitMask.turn_on(
        ImageBitMask.turn_on(IMAGE_VALUES, "SATURATED"), "COSMICRAY"
    )
    for flag in (
        ["SATURATED", "COSMICRAY"],
        ImageBitMask.SATURATED | ImageBitMask.COSMICRAY,
        ImageBitMask.parse("SATURATED | COSMICRAY"),
    ):
        assert_array_equal(
            ImageBitMask.turn_on(IMAGE_VALUES, flag),
            expected,
            err_msg=f"turn_on() did not accept {flag!r}",
        )


@pytest.mark.parametrize(
    "build",
    [
        lambda: ImageBitMask.flagged(IMAGE_VALUES, flag=["SATURATED | BPM", "USER"]),
        lambda: ImageBitMask.turn_on(IMAGE_VALUES, ["SATURATED | BPM"]),
        lambda: ImageBitMask.any_of("SATURATED | BPM"),
    ],
)
def test_a_list_of_bits_holds_no_selection_strings(build):
    """A selection string inside a list of bits is refused, with a hint."""
    with pytest.raises(
        BitMaskError,
        match=re.escape(
            "These are selection strings, not bit names: ['SATURATED | BPM']."
        ),
    ):
        build()


# ----------------------------------------------------------------------
# Headers
# ----------------------------------------------------------------------
def test_header_round_trip():
    """Bit definitions are written to and read back from a header."""
    hdr = ExampleBitMask.to_header()
    assert hdr["EXBIT00"] == "NODATA", (
        "Bit name was not written under its numbered keyword"
    )
    assert hdr.comments["EXBIT00"] == "Pixel has no data", (
        "Bit description was not written as the keyword comment"
    )
    assert hdr["EXBITH"] == ExampleBitMask.fingerprint(), (
        "The fingerprint of the definitions was not written"
    )
    assert ExampleBitMask.parse_header(hdr) == {
        0: "NODATA",
        1: "CR",
        2: "OLDFLAG",
        3: "LOWSNR",
    }, "Parsing the header did not recover the full written bit layout"
    ExampleBitMask.validate_header(hdr)


def test_retiring_a_bit_does_not_invalidate_existing_files(recwarn):
    """
    A file written before a bit was retired still validates, without warning.

    Omitting retired bits from the header record would make every such file
    fail validation.  For the same reason, the retirement marker is left out
    of the fingerprint.
    """

    class BeforeRetirement(BitMask):
        prefix = "EXBIT"
        bits = [
            BitDef("NODATA", 0, "Pixel has no data"),
            BitDef("CR", 1, "Pixel contaminated by a cosmic ray"),
            BitDef("OLDFLAG", 2, "Pixel was rejected by a since-removed test"),
            BitDef("LOWSNR", 3, "Pixel has low signal-to-noise"),
        ]

    hdr = BeforeRetirement.to_header()
    ExampleBitMask.validate_header(hdr)
    assert len(recwarn.list) == 0, (
        f"Retiring a bit made older files warn: {[str(w.message) for w in recwarn.list]}"
    )


def test_long_descriptions_do_not_warn(recwarn):
    """
    An over-long description is truncated deliberately, not by astropy.

    astropy truncates it anyway, but with a VerifyWarning on every write.
    """

    class Verbose(BitMask):
        prefix = "VRB"
        bits = [
            BitDef(
                "AVERYLONGBITNAME",
                0,
                "A description far longer than a FITS card can hold, which must therefore be truncated somewhere, and it may as well be here where it is intentional.",
            ),
        ]

    hdr = Verbose.to_header()
    assert len(recwarn.list) == 0, (
        f"Writing a long description warned: {[str(w.message) for w in recwarn.list]}"
    )
    assert hdr["VRB00"] == "AVERYLONGBITNAME", (
        "The bit name, which is what the mapping needs, must never be truncated"
    )
    assert hdr.comments["VRB00"].endswith("..."), (
        "An over-long description should be marked as truncated"
    )
    Verbose.validate_header(hdr)


@pytest.mark.parametrize(
    "namelen", [1, 4, 8, 12, 20, 30, 40, 50, 60, 64, 65, 66, 67, 68]
)
@pytest.mark.parametrize("desclen", [1, 20, 40, 47, 48, 60, 120, 400])
def test_cards_fit_for_any_name_and_description_length(namelen, desclen, recwarn):
    """
    No combination of bit name and description overruns a FITS card.

    The truncation point depends on the length of the bit name, since the
    value field pushes the comment to the right, so it is swept rather than
    checked at one size.
    """

    class Sweep(BitMask):
        prefix = "SW"
        bits = [BitDef("N" * namelen, 0, "D" * desclen)]

    card = str(Sweep.to_header().cards[0])
    assert len(recwarn.list) == 0, (
        f"name={namelen}, descr={desclen} warned: {[str(w.message) for w in recwarn.list]}"
    )
    assert len(card) <= 80, (
        f"name={namelen}, descr={desclen} produced an {len(card)}-char card"
    )


def test_validate_header_detects_renumbering():
    """A mask written under different definitions is rejected, not reinterpreted."""

    class Renumbered(BitMask):
        prefix = "EXBIT"
        bits = [
            BitDef("NODATA", 0, "Pixel has no data"),
            BitDef("LOWSNR", 1, "Pixel has low signal-to-noise"),
        ]

    hdr = ExampleBitMask.to_header()
    with pytest.raises(BitMaskError, match="do not match"):
        Renumbered.validate_header(hdr)


def test_keywords_do_not_change_as_bits_are_added():
    """A bit's keyword is the same whether the mask has 10 bits or 64."""

    class TenBits(BitMask):
        bits = [BitDef(f"B{i}", i, f"Bit {i}") for i in range(10)]

    class ElevenBits(BitMask):
        bits = [BitDef(f"B{i}", i, f"Bit {i}") for i in range(11)]

    ten, eleven = TenBits.to_header(), ElevenBits.to_header()
    # The fingerprint, BITH, differs, since the definitions do.
    bit_keywords = [keyword for keyword in ten if keyword != "BITH"]
    assert all(eleven[keyword] == ten[keyword] for keyword in bit_keywords), (
        "Adding a bit changed the keywords of the existing bits"
    )
    assert Full64BitMask.to_header()["F63"] == "B63", "Bit 63 should be keyed as F63"


def test_single_digit_keywords_still_validate():
    """A header written with unpadded bit numbers (EXBIT0) is still understood."""
    hdr = fits.Header()
    for i, name in enumerate(ExampleBitMask.all_keys()):
        hdr[f"EXBIT{i}"] = name
    ExampleBitMask.validate_header(hdr)


@pytest.mark.parametrize("prefix", ["TOOLONG", "pixbit", "PIX BT", ""])
def test_invalid_prefix_fails_when_the_class_is_declared(prefix):
    """A prefix that cannot form a valid FITS keyword is rejected at declaration."""
    declared = prefix
    with pytest.raises(BitMaskCodingError, match="prefix"):

        class Invalid(BitMask):
            prefix = declared
            bits = [BitDef("A", 0, "a")]


@pytest.mark.parametrize(
    "prefix",
    ["NAXIS", "TTYPE", "TFORM", "PSCAL", "CTYPE", "CRPIX", "TCRPX", "1CTYP", "PC1_"]
    + ["A_1_", "BP_2_"],
)
def test_prefix_of_indexed_fits_keywords_is_rejected(prefix):
    """
    A prefix that is the stem of standard keywords ending in a number, such as
    NAXIS1, is refused, since parse_header would read those as bits.
    """
    declared = prefix
    with pytest.raises(BitMaskCodingError, match="stem of standard FITS keywords"):

        class Colliding(BitMask):
            prefix = declared
            bits = [BitDef("A", 0, "a")]

    with pytest.raises(BitMaskError, match="stem of standard FITS keywords"):
        ExampleBitMask.to_header(prefix=prefix)


@pytest.mark.parametrize("prefix", ["NAXI", "CTYP", "TTYPES", "PC", "A_", "PIXBIT"])
def test_prefix_near_indexed_fits_keywords_is_accepted(prefix):
    """A prefix that only resembles a keyword stem gives keywords of its own."""
    hdr = ExampleBitMask.to_header(prefix=prefix)
    hdr["NAXIS1"] = 100
    hdr["CTYPE1"] = "RA---TAN"
    hdr["PC1_1"] = 1.0
    ExampleBitMask.validate_header(hdr, prefix=prefix)


def test_header_with_indexed_fits_keywords_validates():
    """Standard keywords beside the bit definitions are not read as bits."""
    hdr = fits.Header()
    hdr["NAXIS"] = 2
    hdr["NAXIS1"] = 100
    hdr["NAXIS2"] = 200
    ExampleBitMask.to_header(hdr)
    assert ExampleBitMask.parse_header(hdr) == {
        ExampleBitMask.bit(key): key for key in ExampleBitMask.all_keys()
    }, "parse_header read keywords other than the bit definitions"


def test_invalid_prefix_override_is_rejected():
    """A prefix passed to a header method is checked like a declared one."""
    with pytest.raises(BitMaskError, match="prefix"):
        ExampleBitMask.to_header(prefix="TOOLONG")
    with pytest.raises(BitMaskError, match="prefix"):
        ExampleBitMask.validate_header(fits.Header(), prefix="TOOLONG")


def test_header_keywords_never_need_hierarch(recwarn):
    """With a 6-character prefix and all 64 bits, every keyword is standard."""

    class Widest(BitMask):
        prefix = "ABCDEF"
        bits = [BitDef(f"B{i}", i, f"Bit {i}") for i in range(64)]

    hdr = Widest.to_header()
    assert len(recwarn.list) == 0, (
        f"Writing the header warned: {[str(w.message) for w in recwarn.list][:3]}"
    )
    assert all(len(keyword) <= 8 for keyword in hdr.keys()), (
        "A keyword exceeded the standard 8 characters"
    )


def _replaced(mask_class, new):
    """Return a mask class's bits, with the bit of the same name replaced."""
    return [new if bit.name == new.name else bit for bit in mask_class.bits.values()]


def test_fingerprint_ignores_retirement_but_not_rewording():
    """The fingerprint changes when a description does, but not on retirement."""

    class Reworded(BitMask):
        prefix = "EXBIT"
        bits = _replaced(ExampleBitMask, BitDef("CR", 1, "Pixel hit by a particle"))

    class Unretired(BitMask):
        prefix = "EXBIT"
        bits = _replaced(
            ExampleBitMask,
            BitDef("OLDFLAG", 2, ExampleBitMask.bits["OLDFLAG"].description),
        )

    assert Reworded.fingerprint() != ExampleBitMask.fingerprint(), (
        "Changing a description did not change the fingerprint"
    )
    assert Unretired.fingerprint() == ExampleBitMask.fingerprint(), (
        "Retiring a bit changed the fingerprint"
    )


def test_changed_description_warns():
    """Matching names with a different fingerprint is a warning, not an error."""

    class Reworded(BitMask):
        prefix = "EXBIT"
        bits = _replaced(ExampleBitMask, BitDef("CR", 1, "Pixel hit by a particle"))

    hdr = ExampleBitMask.to_header()
    with pytest.warns(BitMaskWarning, match="fingerprint"):
        Reworded.validate_header(hdr)


def test_header_without_fingerprint_validates_quietly(recwarn):
    """A header written without a fingerprint is checked by name alone."""
    hdr = ExampleBitMask.to_header()
    del hdr["EXBITH"]
    ExampleBitMask.validate_header(hdr)
    assert len(recwarn.list) == 0, (
        f"A header without a fingerprint warned: {[str(w.message) for w in recwarn.list]}"
    )


def test_validate_header_detects_missing_definitions():
    """A header with no bit definitions cannot be interpreted at all."""
    with pytest.raises(BitMaskError, match="records no bit definitions"):
        ExampleBitMask.validate_header(fits.Header())


def test_header_survives_a_file(tmp_path):
    """The definitions survive an actual FITS write and read."""
    f = tmp_path / "mask.fits"
    mask = ExampleBitMask(shape=(4,))
    mask.turn_on("CR", select=np.array([True, False, True, False]))
    fits.PrimaryHDU(data=mask.array, header=mask.to_header()).writeto(f)
    with fits.open(f) as hdu:
        ExampleBitMask.validate_header(hdu[0].header)
        restored = ExampleBitMask(hdu[0].data)
        assert restored.identical(mask), (
            "Mask values did not survive a round trip through a FITS file"
        )


# ----------------------------------------------------------------------
# Mask instances
# ----------------------------------------------------------------------
def test_constructor_forms():
    """A mask wraps an array, makes a zeroed one, or starts with none."""
    values = np.array([0, 2, 3], dtype=np.int16)
    wrapped = ExampleBitMask(values)
    assert wrapped.array is values, "A wrapped array was copied"
    zeroed = ExampleBitMask(shape=(2, 3))
    assert zeroed.array.dtype == np.uint8, "A new array is not unsigned by default"
    assert_array_equal(zeroed.array, 0, err_msg="A new array is not zeroed")
    assert ExampleBitMask(shape=2, signed=True).array.dtype == np.int8, (
        "signed=True did not make a signed array"
    )
    assert ExampleBitMask().array is None, "A mask made with no arguments has an array"
    assert_array_equal(
        ExampleBitMask([0, 2]).CR, [False, True], err_msg="A list was not accepted"
    )


@pytest.mark.parametrize(
    ("args", "kwargs", "match"),
    [
        ((np.zeros(2, dtype=np.uint8),), {"shape": 2}, "not both"),
        ((np.zeros(2, dtype=np.uint8),), {"signed": True}, "signed"),
        ((np.zeros(2),), {}, "integer type"),
        ((OtherBitMask(shape=2),), {}, "OtherBitMask"),
    ],
)
def test_constructor_errors(args, kwargs, match):
    """Ambiguous or non-integer arguments are refused."""
    with pytest.raises(BitMaskError, match=match):
        ExampleBitMask(*args, **kwargs)


def test_a_mask_with_no_array_refuses_data_operations():
    """Every operation on the data names the ways to give the mask an array."""
    mask = ExampleBitMask()
    for operation in [
        mask.flagged,
        lambda: mask.CR[0],
        lambda: mask.shape,
        lambda: np.asarray(mask),
        lambda: mask[0],
        lambda: mask.turn_on("CR"),
    ]:
        with pytest.raises(BitMaskError, match="no array yet"):
            operation()
    mask.array = np.zeros(2, dtype=np.uint8)
    assert mask.shape == (2,), "Setting the array did not give the mask one"
    with pytest.raises(BitMaskError, match="integer type"):
        mask.array = np.zeros(2)


def test_shared_methods_on_the_class_and_an_instance():
    """
    Each shared method works on raw values from the class and on the array
    from an instance; the instance forms change it in place and return None.
    """
    mask = ExampleBitMask(np.array([0, 1, 2], dtype=np.uint8))
    assert mask.turn_on("LOWSNR", select=[0, 2]) is None, (
        "turn_on on an instance returned"
    )
    assert_array_equal(
        mask.array, [8, 1, 10], err_msg="turn_on did not change the array"
    )
    mask.turn_off("LOWSNR", select=0)
    mask.toggle("CR")
    assert_array_equal(mask.array, [2, 3, 8], err_msg="turn_off or toggle went wrong")
    mask.consolidate("NODATA", "LOWSNR")
    assert_array_equal(mask.array, [2, 11, 8], err_msg="consolidate went wrong")
    assert_array_equal(
        mask.flagged(flag="NODATA"),
        ExampleBitMask.flagged(mask.array, flag="NODATA"),
        err_msg="flagged on an instance differs from the class form",
    )
    assert mask.flagged_bits(1) == ["NODATA", "CR", "LOWSNR"], (
        "flagged_bits on an instance did not report the element"
    )
    assert len(mask.unpack()) == 4, (
        "unpack on an instance did not give one array per bit"
    )


def test_custom_methods_go_in_the_definition():
    """A method declared with the bits works on an instance."""

    class Photometry(BitMask):
        bits = [
            BitDef("NODATA", 0, "No data"),
            BitDef("SATURATED", 1, "Saturated"),
            BitDef("GHOST", 2, "Ghost image"),
        ]

        def bad_for_photometry(self):
            return self.flagged(flag=["NODATA", "SATURATED"])

    mask = Photometry(np.array([0, 2, 4], dtype=np.uint8))
    assert_array_equal(
        mask.bad_for_photometry(),
        [False, True, False],
        err_msg="A custom method failed",
    )


def test_bit_plane_is_lazy_and_indexable():
    """A bit attribute on an instance is a plane that tests only what is indexed."""
    mask = ExampleBitMask(np.array([[0, 2], [2, 3]], dtype=np.uint8))
    plane = mask.CR
    assert isinstance(plane, BitPlane), "An instance bit attribute is not a BitPlane"
    assert plane[0, 1] is np.True_, "Indexing one element did not give a numpy bool"
    assert_array_equal(
        plane[1], [True, True], err_msg="Indexing a row did not give a boolean array"
    )
    assert plane.shape == (2, 2), "A plane does not have the mask's shape"
    assert plane.dtype == bool, "A plane's dtype is not bool"
    assert plane.sum() == 3, "A plane's sum is not the count of set elements"
    assert plane.any(), "A plane with set elements reported none"
    assert len(plane) == 2, "A plane's length is not the mask's"
    assert "CR" in repr(plane), "A plane's repr does not name its bit"


def test_bit_plane_is_a_live_view():
    """A plane reads the mask each time; copy() is a snapshot."""
    mask = ExampleBitMask(shape=(3,))
    plane = mask.CR
    snapshot = plane.copy()
    mask.turn_on("CR", select=1)
    assert_array_equal(
        plane, [False, True, False], err_msg="A plane did not see a change"
    )
    assert_array_equal(snapshot, False, err_msg="A snapshot changed with the mask")


def test_bit_plane_assignment():
    """Assigning to a plane's index sets or clears the bit there only."""
    mask = ExampleBitMask(np.array([1, 1, 3, 3], dtype=np.uint8))
    mask.CR[1:3] = True
    assert_array_equal(mask.array, [1, 3, 3, 3], err_msg="Setting a region went wrong")
    mask.CR[2:] = False
    assert_array_equal(mask.array, [1, 3, 1, 1], err_msg="Clearing a region went wrong")
    mask.CR[[0, 3]] = np.array([True, False])
    assert_array_equal(
        mask.array, [3, 3, 1, 1], err_msg="Assigning an array went wrong"
    )
    with pytest.raises(BitMaskError, match="boolean"):
        mask.CR[0] = 1


def test_bit_attribute_assignment():
    """Assigning to the attribute sets where True and clears elsewhere."""
    mask = ExampleBitMask(np.array([2, 2, 0], dtype=np.uint8))
    mask.CR = np.array([True, False, True])
    assert_array_equal(
        mask.array, [2, 0, 2], err_msg="Assigning a selection went wrong"
    )
    mask.CR = False
    assert_array_equal(
        mask.array, 0, err_msg="Assigning False did not clear everywhere"
    )
    mask.NODATA = mask.CR
    assert_array_equal(mask.array, 0, err_msg="Assigning another plane went wrong")
    with pytest.raises(AttributeError, match="cannot be deleted"):
        del mask.CR


def test_retired_bit_planes():
    """A retired bit's plane reads and clears, but refuses to set it."""
    mask = ExampleBitMask(np.array([4, 0], dtype=np.uint8))
    assert_array_equal(
        mask.OLDFLAG, [True, False], err_msg="A retired bit could not be read"
    )
    with pytest.raises(BitMaskError, match="retired"):
        mask.OLDFLAG[1] = True
    mask.OLDFLAG = False
    assert_array_equal(mask.array, 0, err_msg="A retired bit could not be cleared")


def test_bit_planes_work_as_boolean_arrays():
    """Operators, ufuncs and indexing use the computed plane."""
    mask = ExampleBitMask(np.array([0, 1, 2, 3], dtype=np.uint8))
    data = np.arange(4.0)
    assert_array_equal(data[mask.CR], [2.0, 3.0], err_msg="A plane did not index data")
    both = mask.CR & mask.NODATA
    assert isinstance(both, np.ndarray), "An operator on planes did not give an array"
    assert_array_equal(
        both, [False, False, False, True], err_msg="& on planes is wrong"
    )
    assert_array_equal(
        ~mask.CR, [True, True, False, False], err_msg="~ on a plane is wrong"
    )


def test_mask_gives_its_bits_for_an_integer_type():
    """An integer dtype gives the bit values; casts that lose bits raise."""
    mask = ExampleBitMask(np.array([0, 1, 4, 8], dtype=np.uint8))
    assert_array_equal(
        np.asarray(mask, dtype=np.uint16),
        [0, 1, 4, 8],
        err_msg="Bit values were not given",
    )
    with pytest.raises(BitMaskError, match="could lose bits"):
        np.asarray(ExampleBitMask(np.zeros(2, dtype=np.uint16)), dtype=np.uint8)
    with pytest.raises(BitMaskError, match="booleans or to an integer"):
        np.asarray(mask, dtype=float)
    assert not hasattr(mask, "astype"), "A mask has an ambiguous astype"


def test_mask_has_no_default_array():
    """A mask converts only to a named type; dtype=bool means any bit set."""
    mask = ExampleBitMask(np.array([0, 1, 4, 8], dtype=np.uint8))
    with pytest.raises(BitMaskError, match="without a type"):
        np.asarray(mask)
    data = np.arange(4.0)
    with pytest.raises(BitMaskError, match=r"mask\.flagged\(\)"):
        data[mask]
    expected = [False, True, True, True]
    assert_array_equal(
        np.asarray(mask, dtype=bool),
        expected,
        err_msg="dtype=bool is not True wherever a bit is set",
    )
    assert_array_equal(
        np.ma.array(data, mask=mask).mask,
        expected,
        err_msg="np.ma did not mask wherever a bit is set",
    )
    with pytest.raises(ValueError, match="without a copy"):
        np.asarray(mask, dtype=bool, copy=False)
    assert_array_equal(
        data[mask.flagged(flag="LOWSNR")], [3.0], err_msg="flagged() did not index"
    )


def test_numpy_treats_a_mask_as_its_integers():
    """Every ufunc and function but the bit operators sees the integer array."""
    mask = ExampleBitMask(np.array([0, 1, 4, 8], dtype=np.uint8))
    assert_array_equal(
        np.logical_or(mask, [True, False, False, False]),
        [True, True, True, True],
        err_msg="logical_or did not treat the mask as integers",
    )
    added = mask + 1
    assert type(added) is np.ndarray, "Arithmetic on a mask did not give an array"
    assert_array_equal(added, [1, 2, 5, 9], err_msg="mask + 1 is not on the integers")
    assert_array_equal(
        mask < 4, [True, True, False, False], err_msg="< is not on the integers"
    )
    assert np.count_nonzero(mask) == 3, "count_nonzero did not see the integers"
    assert_array_equal(
        np.concatenate([mask, mask]),
        [0, 1, 4, 8, 0, 1, 4, 8],
        err_msg="concatenate did not see the integers",
    )
    assert np.sum(mask) == 13, "np.sum did not add the integers"
    assert mask.dtype == np.uint8, "A mask's dtype is not its array's"
    assert mask.any(), "any() did not test the integers"
    assert not mask.all(), "all() did not test the integers"
    assert mask.sum() == 13, "sum() did not add the integers"
    assert bool(ExampleBitMask(np.array([4], dtype=np.uint8))), (
        "bool() did not test the integer, retired bit included"
    )
    with pytest.raises(BitMaskError, match="Only the bit operators"):
        mask += 1
    assert_array_equal(mask.array, [0, 1, 4, 8], err_msg="A refused += changed it")


def test_mask_bit_operators():
    """|, &, ^ and ~ work on the bits and return a mask of the same class."""
    a = ExampleBitMask(np.array([1, 2, 0, 4], dtype=np.uint8))
    b = ExampleBitMask(np.array([2, 2, 8, 0], dtype=np.uint8))
    for result, expected, name in [
        (a | b, [3, 2, 8, 4], "|"),
        (a & b, [0, 2, 0, 0], "&"),
        (a ^ b, [3, 0, 8, 4], "^"),
        (np.bitwise_and(a, b), [0, 2, 0, 0], "np.bitwise_and"),
    ]:
        assert type(result) is ExampleBitMask, f"{name} did not give a mask"
        assert_array_equal(
            result.array, expected, err_msg=f"{name} did not work on the bits"
        )
    # NODATA, CR and LOWSNR are 1, 2 and 8.  OLDFLAG (4) is retired and 16 is
    # undeclared, so ~ leaves both as they are.
    with pytest.warns(BitMaskWarning, match=r"declare: \[4\]"):
        stray = ExampleBitMask(np.array([1, 2, 0, 4, 16], dtype=np.uint8))
    inverted = ~stray
    assert type(inverted) is ExampleBitMask, "~ did not give a mask"
    assert_array_equal(
        inverted.array,
        [10, 9, 11, 15, 27],
        err_msg="~ did not toggle only the declared, active bits",
    )
    wide = ExampleBitMask(np.array([0, 0, 0, 0], dtype=np.uint16))
    assert (a | wide).array.dtype == np.uint16, "| did not give the wider type"
    with pytest.raises(BitMaskError, match="no common integer type"):
        ExampleBitMask(np.zeros(1, dtype=np.uint64)) | ExampleBitMask(
            np.zeros(1, dtype=np.int64)
        )


@pytest.mark.parametrize(
    "combine",
    [
        lambda x, y: x | y,
        lambda x, y: x & y,
        lambda x, y: x ^ y,
        lambda x, y: y | x,
        lambda x, y: x == y,
        lambda x, y: x != y,
    ],
    ids=["or", "and", "xor", "reflected-or", "eq", "ne"],
)
@pytest.mark.parametrize(
    ("other", "match"),
    [
        (
            OtherBitMask(np.array([1, 0, 0], dtype=np.uint8)),
            "different bit definitions",
        ),
        (np.array([True, False, True]), "not an array of bool"),
        (np.array([1, 0, 2], dtype=np.uint8), "not an array of uint8"),
        (24, "not the raw value 24"),
    ],
    ids=["other-class", "boolean", "integers", "python-int"],
)
def test_mask_operators_refuse_other_operands(combine, other, match):
    """Bit operators and == take only masks of the same class."""
    mask = ExampleBitMask(np.array([1, 2, 0], dtype=np.uint8))
    with pytest.raises(BitMaskError, match=match):
        combine(mask, other)


def test_mask_operators_refuse_planes_and_selectors():
    """A bit plane is boolean and a selector is not data, so both are refused."""
    mask = ExampleBitMask(np.array([1, 2, 0], dtype=np.uint8))
    with pytest.raises(BitMaskError, match="BitPlane"):
        mask | mask.CR
    with pytest.raises(BitMaskError, match="BitPlane"):
        mask.CR | mask
    with pytest.raises(TypeError, match="BitSelector"):
        _ = mask == ExampleBitMask.CR
    with pytest.raises(TypeError, match="BitSelector"):
        mask | ExampleBitMask.CR


def test_mask_equality():
    """== and != compare values element by element; identical() whole masks."""
    a = ExampleBitMask(np.array([1, 2, 0], dtype=np.uint8))
    b = ExampleBitMask(np.array([1, 3, 0], dtype=np.uint8))
    assert_array_equal(
        a == b, [True, False, True], err_msg="== did not compare the values"
    )
    assert_array_equal(
        a != b, [False, True, False], err_msg="!= did not compare the values"
    )
    assert not a.identical(b), "identical() did not compare whole masks"


def test_mask_in_place_operators():
    """|=, &=, ^= and np.invert(out=) write into the same array."""
    a = ExampleBitMask(np.array([1, 2, 0], dtype=np.uint8))
    array = a.array
    same = a
    same |= ExampleBitMask(np.array([2, 4, 0], dtype=np.uint8))
    assert same is a, "|= did not keep the same mask"
    assert same.array is array, "|= did not work in the same array"
    assert_array_equal(array, [3, 6, 0], err_msg="|= did not combine the bits")
    a &= ExampleBitMask(np.array([1, 6, 0], dtype=np.uint8))
    assert_array_equal(array, [1, 6, 0], err_msg="&= did not work on the bits")
    a ^= ExampleBitMask(np.array([1, 2, 0], dtype=np.uint8))
    assert_array_equal(array, [0, 4, 0], err_msg="^= did not work on the bits")
    np.invert(a, out=a)
    assert_array_equal(array, [11, 15, 11], err_msg="invert(out=) went wrong")
    assert a.array is array, "The in-place operators replaced the array"
    with pytest.raises(BitMaskError, match="lose bits"):
        a |= ExampleBitMask(np.array([1, 0, 0], dtype=np.uint16))
    with pytest.raises(BitMaskError, match="different bit definitions"):
        a &= OtherBitMask(np.array([1, 0, 0], dtype=np.uint8))
    with pytest.raises(BitMaskError, match="not an array of bool"):
        a ^= np.array([True, False, False])
    with pytest.raises(BitMaskError, match="written into a ExampleBitMask"):
        np.bitwise_or(a, a, out=np.zeros(3, dtype=np.uint8))
    assert_array_equal(array, [11, 15, 11], err_msg="A refused operator changed it")


def test_mask_reduce_accumulate_and_outer():
    """
    reduce, accumulate and outer work on the bits; arrays come back as masks.

    A reduction to a single value gives a plain integer, as indexing one
    element does.
    """
    cube = ExampleBitMask(np.array([[1, 0, 2], [8, 0, 2]], dtype=np.uint8))
    combined = np.bitwise_or.reduce(cube, axis=0)
    assert type(combined) is ExampleBitMask, "reduce did not give a mask"
    assert_array_equal(combined.array, [9, 0, 2], err_msg="or.reduce is wrong")
    assert_array_equal(
        np.bitwise_and.reduce(cube, axis=0).array,
        [0, 0, 2],
        err_msg="and.reduce is wrong",
    )
    total = np.bitwise_or.reduce(cube, axis=None)
    assert isinstance(total, np.uint8), "A full reduction is not a numpy integer"
    assert total == 11, "A full reduction did not combine every bit"
    assert_array_equal(
        np.bitwise_xor.accumulate(cube, axis=0).array,
        [[1, 0, 2], [9, 0, 0]],
        err_msg="xor.accumulate is wrong",
    )
    row = ExampleBitMask(np.array([1, 2], dtype=np.uint8))
    outer = np.bitwise_or.outer(row, row)
    assert type(outer) is ExampleBitMask, "outer did not give a mask"
    assert_array_equal(outer.array, [[1, 3], [3, 2]], err_msg="or.outer is wrong")
    target = ExampleBitMask(np.zeros(3, dtype=np.uint8))
    assert np.bitwise_or.reduce(cube, axis=0, out=target) is target, (
        "reduce with out= did not return the target"
    )
    assert_array_equal(target.array, [9, 0, 2], err_msg="reduce did not fill out=")
    wide = np.bitwise_or.reduce(cube, axis=0, dtype=np.uint16)
    assert wide.array.dtype == np.uint16, "reduce did not use a wider dtype"


def test_mask_ufunc_methods_refused():
    """at, initial=, a narrowing dtype and other operands are refused."""
    mask = ExampleBitMask(np.array([1, 2, 0], dtype=np.uint8))
    with pytest.raises(BitMaskError, match="raw integers"):
        np.bitwise_or.at(mask, [0], 2)
    with pytest.raises(BitMaskError, match="initial= is a raw value"):
        np.bitwise_or.reduce(mask, initial=0)
    with pytest.raises(BitMaskError, match="without losing bits"):
        np.bitwise_or.reduce(
            ExampleBitMask(np.array([1], dtype=np.uint16)), dtype=np.uint8
        )
    with pytest.raises(BitMaskError, match="different bit definitions"):
        np.bitwise_or.outer(mask, OtherBitMask(np.array([1], dtype=np.uint8)))
    with pytest.raises(BitMaskError, match="not an array of uint8"):
        np.bitwise_or.outer(mask, np.array([1], dtype=np.uint8))
    assert_array_equal(mask.array, [1, 2, 0], err_msg="A refused method changed it")


def test_mask_indexing():
    """Slices give a mask holding a view; one element gives its integer."""
    mask = ExampleBitMask(np.array([[0, 2], [1, 0]], dtype=np.uint8))
    row = mask[0]
    assert isinstance(row, ExampleBitMask), "A slice is not a mask"
    assert np.shares_memory(row.array, mask.array), "A slice copied its values"
    element = mask[0, 1]
    assert isinstance(element, np.uint8), "One element is not a numpy integer"
    assert element == 2, "One element did not give its value"
    assert [int(x) for x in mask[1]] == [1, 0], "Iterating a mask went wrong"


def test_mask_assignment():
    """Integers and same-class masks are copied in; booleans are refused."""
    mask = ExampleBitMask(np.zeros(3, dtype=np.uint8))
    mask[0] = 2
    mask[1:] = ExampleBitMask(np.array([1, 8], dtype=np.uint8))
    assert_array_equal(
        mask.array, [2, 1, 8], err_msg="Assignment did not copy the values"
    )
    with pytest.raises(BitMaskError, match="which bit"):
        mask[0] = True
    with pytest.raises(BitMaskError, match="OtherBitMask"):
        mask[0:1] = OtherBitMask(np.array([1], dtype=np.uint8))
    with pytest.raises(BitMaskError, match="integer type"):
        mask[0] = 1.5


def test_mask_copy_identical_and_pickle():
    """copy() is independent, identical() compares masks, and masks pickle."""
    mask = ExampleBitMask(np.array([0, 2], dtype=np.uint8))
    copied = mask.copy()
    assert copied.identical(mask), "A copy is not identical to its original"
    copied.turn_on("NODATA")
    assert not copied.identical(mask), "Changing a copy changed the original"
    assert not mask.identical(OtherBitMask(mask.array)), (
        "Masks of different classes were identical"
    )
    assert ExampleBitMask().identical(ExampleBitMask()), (
        "Two empty masks were not identical"
    )
    assert pickle.loads(pickle.dumps(mask)).identical(mask), "A mask did not pickle"


def test_mask_repr():
    """The repr names the class and summarizes the bits set."""
    mask = ExampleBitMask(np.array([0, 2, 3], dtype=np.uint8))
    assert repr(mask) == (
        "ExampleBitMask(shape=(3,), dtype=uint8; 2 of 3 flagged; NODATA: 1, CR: 2)"
    ), "The repr does not summarize the mask"
    assert repr(ExampleBitMask()) == "ExampleBitMask(no array)", (
        "An empty mask's repr is wrong"
    )


@pytest.mark.parametrize(
    ("name", "class_form", "instance_form"),
    [
        ("flagged", "(array, flag=None, invert=False)", "(flag=None, invert=False)"),
        ("flagged_bits", "(value)", "(index)"),
        ("turn_on", "(array, flag)", "(flag, *, select=None)"),
        ("turn_off", "(array, flag)", "(flag, *, select=None)"),
        ("toggle", "(array, flag)", "(flag, *, select=None)"),
        (
            "consolidate",
            "(array, flag, consolidated_flag)",
            "(flag, consolidated_flag, *, select=None)",
        ),
        ("unpack", "(array, flag=None)", "(flag=None)"),
        ("undeclared", "(array)", "()"),
    ],
)
def test_shared_method_forms(name, class_form, instance_form):
    """
    A shared method has one docstring for both forms, and each form has its
    own signature.
    """
    mask = ExampleBitMask(shape=2)
    on_class, on_instance = getattr(ExampleBitMask, name), getattr(mask, name)
    assert on_class.__doc__ == on_instance.__doc__, (
        f"The two forms of {name} have different docstrings"
    )
    text = " ".join(on_class.__doc__.split())
    assert "Called on the class" in text, (
        f"The docstring of {name} does not describe the class form"
    )
    assert "Called on an instance" in text, (
        f"The docstring of {name} does not describe the instance form"
    )
    assert str(inspect.signature(on_class)) == class_form, (
        f"The class form of {name} has the wrong signature"
    )
    assert str(inspect.signature(on_instance)) == instance_form, (
        f"The instance form of {name} has the wrong signature"
    )


def test_select_is_given_by_keyword():
    """The instance forms that change the array take select only by keyword."""
    mask = ExampleBitMask(shape=2)
    with pytest.raises(
        TypeError,
        match=re.escape(
            "mask.consolidate() takes only flag and consolidated_flag by position; "
            "give select by keyword."
        ),
    ):
        mask.consolidate("NODATA", "LOWSNR", 0)


def test_bit_63_through_a_mask():
    """A mask can set and read bit 63 by name."""
    mask = Full64BitMask(shape=(3,))
    mask.turn_on("B63", select=np.array([True, False, True]))
    assert_array_equal(
        mask.B63,
        [True, False, True],
        err_msg="Bit 63 was not set exactly where selected",
    )
    assert mask.flagged_bits(0) == ["B63"], (
        "Bit 63 was not reported at a selected element"
    )


# ----------------------------------------------------------------------
# Combining two masks
# ----------------------------------------------------------------------
def test_mask_or_keeps_the_bits_of_one_class():
    """Two masks of the same class are combined bit by bit."""
    mask1 = ImageBitMask(np.array([1, 0, 8], dtype=np.uint8))
    mask2 = ImageBitMask(np.array([2, 0, 8], dtype=np.uint8))
    combined = mask_or(mask1, mask2)
    assert type(combined) is ImageBitMask, "The result is not a mask of the class"
    assert_array_equal(
        combined.array, [3, 0, 8], err_msg="The bits of both masks were not kept"
    )
    assert combined.array is not mask1.array, "The result shares the first array"
    assert_array_equal(mask1.array, [1, 0, 8], err_msg="The first mask was changed")


@pytest.mark.parametrize(
    "mask1, mask2",
    [
        (np.array([True, False, False]), np.array([False, False, True])),
        (ImageBitMask(np.array([4, 0, 0], dtype=np.uint8)), [False, False, True]),
        ([True, False, False], ImageBitMask(np.array([0, 0, 64], dtype=np.uint8))),
        (np.array([1, 0, 0]), np.array([0, 0, 2])),
    ],
    ids=["booleans", "mask-and-list", "list-and-mask", "integers"],
)
def test_mask_or_gives_booleans_without_two_masks(mask1, mask2):
    """Any pair without two masks of one class is combined as booleans."""
    combined = mask_or(mask1, mask2)
    assert isinstance(combined, np.ndarray), "The result is not an array"
    assert combined.dtype == bool, "The result is not boolean"
    assert_array_equal(
        combined,
        [True, False, True],
        err_msg="An element is not masked exactly where either mask is set",
    )


def test_mask_or_warns_for_two_classes():
    """Masks of two classes are combined as booleans, with a warning."""
    mask1 = ImageBitMask(np.array([1, 0, 0], dtype=np.uint8))
    mask2 = OtherBitMask(np.array([0, 0, 2], dtype=np.uint8))
    with pytest.warns(
        BitMaskWarning,
        match=r"of two classes, ImageBitMask and OtherBitMask, .* bits were dropped",
    ):
        combined = mask_or(mask1, mask2)
    assert_array_equal(
        combined,
        [True, False, True],
        err_msg="Masks of two classes were not combined as booleans",
    )


def test_mask_or_passes_keywords_to_the_ufunc():
    """Keywords such as out are passed to the ufunc."""
    out = np.zeros(3, dtype=bool)
    result = mask_or([True, False, False], [False, False, True], out=out)
    assert result is out, "The result was not written into out"
    assert_array_equal(
        out, [True, False, True], err_msg="out does not hold the combined mask"
    )


# ----------------------------------------------------------------------
# Less common paths, and the text of common errors
# ----------------------------------------------------------------------
def test_bit_is_not_equal_to_other_types():
    """A BitDef equals only another BitDef, not a tuple of its fields."""
    bit = BitDef("CR", 1, "Cosmic ray")
    assert bit != ("CR", 1, "Cosmic ray"), "A BitDef compared equal to a tuple"


@pytest.mark.parametrize("bitmask", [int, ImageBitMask(shape=2), "ImageBitMask"])
def test_selector_needs_a_mask_class(bitmask):
    """A selector is built for a BitMask subclass, not an instance or a name."""
    with pytest.raises(TypeError, match="Expected a BitMask subclass"):
        BitSelector(bitmask, "NODATA")


def test_bit_plane_behaves_as_a_boolean_array():
    """A bit plane reads as the boolean array of where its bit is set."""
    mask = ExampleBitMask(np.array([[0, 2], [3, 2]], dtype=np.uint8))
    plane = mask.CR
    assert plane.name == "CR", "A plane does not know its bit's name"
    assert (plane.ndim, plane.size, len(plane)) == (2, 4, 2), (
        "A plane's ndim, size and length are not the mask's"
    )
    assert_array_equal(
        list(plane)[0], [False, True], err_msg="Iterating a plane does not give rows"
    )
    assert not plane.all(), "all() is true though one element lacks the bit"
    assert_array_equal(
        np.array(plane.nonzero()),
        [[0, 1, 1], [1, 0, 1]],
        err_msg="nonzero() does not give where the bit is set",
    )
    assert bool(ExampleBitMask(np.array([2], dtype=np.uint8)).CR), (
        "A one-element plane with its bit set is not true"
    )
    with pytest.raises(ValueError, match="ambiguous"):
        bool(plane)
    with pytest.raises(ValueError, match="without a copy"):
        np.asarray(plane, copy=False)
    with pytest.raises(BitMaskError, match="cannot hold the result"):
        np.logical_and(plane, True, out=plane)


def test_other_class_attributes_can_be_deleted():
    """Only the bit definition is fixed; other class attributes are not."""

    class Annotated(BitMask):
        bits = [BitDef("A", 0, "A bit")]
        note = "temporary"

    del Annotated.note
    assert not hasattr(Annotated, "note"), "A plain class attribute was not deleted"


def test_flagged_on_a_class_with_no_bits():
    """With no bits declared, nothing is flagged, in arrays and scalars."""

    class NoBits(BitMask):
        pass

    values = np.zeros(3, dtype=np.uint8)
    assert_array_equal(
        NoBits.flagged(values),
        [False, False, False],
        err_msg="A class with no bits flagged an element",
    )
    assert_array_equal(
        NoBits.flagged(values, invert=True),
        [True, True, True],
        err_msg="invert did not flip an empty flag array",
    )
    assert NoBits.flagged(5) is False, "A scalar was flagged with no bits declared"
    assert NoBits.flagged(5, invert=True) is True, "invert did not flip a scalar"


def test_consolidate_a_scalar():
    """consolidate on one value sets the bit only if the selection is met."""
    B = ImageBitMask
    assert B.consolidate(8, "SATURATED", "USER") == 72, (
        "consolidate did not set USER on a saturated value"
    )
    assert B.consolidate(1, "SATURATED", "USER") == 1, (
        "consolidate changed a value that does not meet the selection"
    )


def test_class_method_given_an_instance():
    """A class method given an instance of its class uses the instance's array."""
    mask = ImageBitMask(np.array([8, 0], dtype=np.uint8))
    assert_array_equal(
        ImageBitMask.flagged(mask, flag="SATURATED"),
        [True, False],
        err_msg="A class method did not read an instance's array",
    )


def test_mask_shape_attributes_and_removing_the_array():
    """A mask reports its array's ndim and size, and its array can be removed."""
    mask = ImageBitMask(shape=(2, 3))
    assert (mask.ndim, mask.size) == (2, 6), "ndim and size are not the array's"
    mask.array = None
    assert mask.array is None, "Setting the array to None did not remove it"
    assert repr(mask) == "ImageBitMask(no array)", "A mask with no array has an array"


def test_equality_cannot_write_into_a_mask():
    """The boolean result of == cannot be written into a mask."""
    a = ImageBitMask(np.zeros(2, dtype=np.uint8))
    b = ImageBitMask(np.zeros(2, dtype=np.uint8))
    with pytest.raises(BitMaskError, match="boolean, which a mask cannot hold"):
        np.equal(a, b, out=a)


@pytest.mark.parametrize(
    ("cause", "error", "message"),
    [
        (
            lambda: ImageBitMask.flagged(np.zeros(2)),
            BitMaskError,
            "Mask values must have an integer type, not float64.",
        ),
        (
            lambda: ImageBitMask.flagged_bits(np.array([1])),
            BitMaskError,
            "Expected a single integer, got ndarray.",
        ),
        (
            lambda: ImageBitMask.turn_on(
                np.zeros(2, dtype=np.uint8), ImageBitMask.SATURATED.none_of("USER")
            ),
            BitMaskError,
            (
                "SATURATED &! USER is not a set of bit names: it says which elements "
                "to test, not which bits to change."
            ),
        ),
        (
            lambda: ExampleBitMask.turn_on(np.zeros(2, dtype=np.uint8), "OLDFLAG"),
            BitMaskError,
            (
                "Retired bits of ExampleBitMask cannot be set: ['OLDFLAG'].  They are "
                "kept only so that the remaining bits do not change position, and so "
                "that masks written before they were retired can still be read."
            ),
        ),
        (
            lambda: Full64BitMask.turn_on(np.zeros(2, dtype=np.uint8), "B9"),
            BitMaskError,
            (
                "B9 is bit 9 of Full64BitMask, which does not fit in a value of type "
                "uint8.  Use Full64BitMask.minimum_dtype() or wider."
            ),
        ),
        (
            lambda: ImageBitMask.SATURATED.none_of("SATURATED"),
            BitMaskError,
            "SATURATED &! SATURATED selects nothing: no element can match it.",
        ),
        (
            lambda: ImageBitMask.parse("SATURATED &"),
            BitMaskError,
            (
                "Cannot parse 'SATURATED &': it ends where a bit name, '*' or '(' was "
                "expected."
            ),
        ),
        (
            lambda: ImageBitMask.flagged(np.zeros(2, dtype=np.uint8), flag=3),
            BitMaskError,
            (
                "A flag must be a bit name, a BitSelector or a list of them, not the "
                "raw value 3.  Use ImageBitMask.from_value() for the bits of an "
                "integer value."
            ),
        ),
        (
            lambda: ImageBitMask.NODATA | OtherBitMask.NODATA,
            BitMaskError,
            (
                "The selector <OtherBitMask.NODATA: 0b1> cannot be used with "
                "ImageBitMask: they are different bit definitions."
            ),
        ),
        (
            lambda: ImageBitMask(shape=2) | OtherBitMask(shape=2),
            BitMaskError,
            (
                "A mask of OtherBitMask cannot be used with ImageBitMask: they are "
                "different bit definitions."
            ),
        ),
        (
            lambda: ImageBitMask().flagged(),
            BitMaskError,
            (
                "This ImageBitMask has no array yet.  Give one to the constructor, "
                "ImageBitMask(array) or ImageBitMask(shape=...), or set mask.array."
            ),
        ),
        (
            lambda: np.uint8(3) == ImageBitMask.SATURATED,
            TypeError,
            (
                "A BitSelector cannot be used in a comparison with mask values, since "
                "comparing or combining raw values with bits by value is error-prone.  "
                "Test the values with flagged(values, flag=selector), or use "
                "int(selector) if the combined value is really needed."
            ),
        ),
    ],
)
def test_common_error_messages_in_full(cause, error, message):
    """
    The most common errors give their whole message, which a short match
    would not check.
    """
    with pytest.raises(error, match=f"^{re.escape(message)}$"):
        cause()


# ----------------------------------------------------------------------
# astropy's bit flag name maps, and its deprecated interface
# ----------------------------------------------------------------------
# A map made from a mask class, which issues no deprecation warning.
IMAGE_DQ = ImageBitMask.to_flag_name_map(name="ImageDQ")

# A class made from a map, found by pickle as this module's ConvertedBitMask.
ConvertedBitMask = BitMask.from_flag_name_map(
    IMAGE_DQ, name="ConvertedBitMask", prefix="MASK", module=__name__
)

# Values using only the declared bits of ImageBitMask, since astropy's
# functions test every bit and BitMask.flagged only the declared ones.
MIGRATION_VALUES = np.array([0, 1, 8, 9, 16, 24, 72, 127], dtype=np.uint8)


def _define_flag_name_map():
    """
    Define a map as astropy's documentation does: subclassed, with a gap, a
    flag without a comment, a lower-case name, and an inherited flag.

    Returns
    -------
    type
        The subclass of the deprecated map.
    """
    with pytest.warns(AstropyDeprecationWarning, match="BitFlagNameMap is deprecated"):

        class StDQ(BitFlagNameMap):
            CR = 1, "Cosmic ray"
            cloudy = 4
            RAINY = 8, "Dome closed"

    with pytest.warns(AstropyDeprecationWarning, match="BitFlagNameMap is deprecated"):

        class StCam1DQ(StDQ):
            HOT = 16, "Hot pixel"
            DEAD = 2**63

    return StCam1DQ


@pytest.mark.parametrize(
    ("call", "match"),
    [
        (
            lambda: bitfield_to_boolean_mask(MIGRATION_VALUES, ignore_flags=8),
            "bitfield_to_boolean_mask function is deprecated",
        ),
        (
            lambda: interpret_bit_flags("4,8"),
            r"interpret_bit_flags function is deprecated(.|\n)*Use BitMask\.parse",
        ),
        (
            lambda: extend_bit_flag_map("StDQ", CR=1),
            "extend_bit_flag_map function is deprecated",
        ),
        (
            lambda: IMAGE_DQ + [("EXTRA", 128)],
            "Adding to a BitFlagNameMap is deprecated",
        ),
    ],
)
def test_astropy_functions_are_deprecated(call, match):
    """Each deprecated function warns once, pointing at its caller."""
    with pytest.warns(AstropyDeprecationWarning, match=match) as record:
        call()
    assert len(record) == 1, (
        f"A deprecated call issued {len(record)} warnings rather than one"
    )
    assert record[0].filename == __file__, (
        "The deprecation warning does not point at the caller"
    )


def test_defining_a_flag_name_map_is_deprecated():
    """Subclassing BitFlagNameMap warns once, at the class statement."""
    with pytest.warns(
        AstropyDeprecationWarning, match="Use a BitMask subclass instead"
    ) as record:

        class StDQ(BitFlagNameMap):
            CR = 1

    assert len(record) == 1, "Defining a map did not warn exactly once"
    assert record[0].filename == __file__, (
        "The deprecation warning does not point at the class statement"
    )
    assert StDQ.cr == 1, "The deprecated map no longer works"


def test_from_flag_name_map():
    """Each flag, inherited or not, becomes a bit in its original case."""
    converted = BitMask.from_flag_name_map(_define_flag_name_map(), prefix="ST")
    assert converted.__name__ == "StCam1DQ", "The class did not take the map's name"
    assert issubclass(converted, BitMask), "The class is not a BitMask"
    assert list(converted.bits.values()) == [
        BitDef("CR", 0, "Cosmic ray"),
        BitDef("cloudy", 2, ""),
        BitDef("RAINY", 3, "Dome closed"),
        BitDef("HOT", 4, "Hot pixel"),
        BitDef("DEAD", 63, ""),
    ], "The bits do not match the map's flags"
    assert converted.prefix == "ST", "The prefix was not set"
    assert converted.__module__ == "astropy.nddata.bitmask", (
        "Without module=, the class does not record this module"
    )


def test_from_flag_name_map_on_a_subclass():
    """Called on a subclass, the new class inherits its methods."""

    class WithMethods(BitMask):
        def count(self):
            return int(np.count_nonzero(self.flagged()))

    converted = WithMethods.from_flag_name_map(IMAGE_DQ)
    assert issubclass(converted, WithMethods), "The class is not a subclass"
    assert converted(np.array([0, 3, 8])).count() == 2, "The method was not inherited"


def test_flag_name_map_round_trip():
    """A mask class survives conversion to a map and back."""
    assert list(ConvertedBitMask.bits.values()) == list(ImageBitMask.bits.values()), (
        "The bits changed in the round trip"
    )
    assert ConvertedBitMask.fingerprint() == ImageBitMask.fingerprint(), (
        "The fingerprint changed in the round trip"
    )


def test_converted_class_pickles_with_module():
    """With module=__name__ and a module-level name, a converted mask pickles."""
    mask = ConvertedBitMask(np.array([0, 9], dtype=np.uint8))
    assert pickle.loads(pickle.dumps(mask)).identical(mask), (
        "A mask of a class made with module=__name__ did not pickle"
    )
    unregistered = BitMask.from_flag_name_map(IMAGE_DQ)
    with pytest.raises(pickle.PicklingError, match="ImageDQ"):
        pickle.dumps(unregistered(np.array([0, 9], dtype=np.uint8)))


@pytest.mark.parametrize(
    ("flags", "kwargs", "error", "match"),
    [
        (None, {}, BitMaskError, "is not a BitFlagNameMap subclass"),
        ({"WIDE": 2**64}, {}, BitMaskError, "2\\*\\*64, beyond bit 63"),
        ({"keys": 1}, {}, BitMaskCodingError, "the name of a BitMask attribute"),
        ({"CR": 1}, {"prefix": "lower"}, BitMaskCodingError, "prefix"),
    ],
)
def test_from_flag_name_map_errors(flags, kwargs, error, match):
    """A map that cannot be declared as bits is refused."""
    if flags is None:
        flag_name_map = dict
    else:
        with pytest.warns(AstropyDeprecationWarning, match="deprecated"):
            flag_name_map = extend_bit_flag_map("Bad", **flags)
    with pytest.raises(error, match=match):
        BitMask.from_flag_name_map(flag_name_map, **kwargs)


def test_to_flag_name_map():
    """Each bit, retired or not, becomes a flag with its description."""
    flag_name_map = ExampleBitMask.to_flag_name_map()
    assert issubclass(flag_name_map, BitFlagNameMap), "The map is not a BitFlagNameMap"
    assert repr(flag_name_map) == "<BitFlagNameMap 'ExampleBitMask'>", (
        "The map did not take the class's name"
    )
    assert [flag_name_map[key] for key in ExampleBitMask.all_keys()] == [1, 2, 4, 8], (
        "The flag values are not the bit values"
    )
    assert vars(flag_name_map.CR)["__doc__"] == "Pixel contaminated by a cosmic ray", (
        "A bit's description did not become its flag's comment"
    )
    assert flag_name_map.oldflag == 4, "A retired bit is missing from the map"
    assert Full64BitMask.to_flag_name_map().B63 == 2**63, "Bit 63 is missing"
    with pytest.raises(AttributeError, match="read-only"):
        flag_name_map.CR = 8


def test_to_flag_name_map_refuses_names_differing_in_case():
    """A map looks names up without regard to case, so it cannot hold both."""

    class Unmappable(BitMask):
        bits = [BitDef("CR", 0, ""), BitDef("cr", 1, "")]

    with pytest.raises(BitMaskError, match="differ only in case"):
        Unmappable.to_flag_name_map()


B = ImageBitMask


@pytest.mark.parametrize(
    ("kwargs", "flag", "invert"),
    [
        ({}, None, False),
        ({"ignore_flags": 0}, None, False),
        ({"ignore_flags": 24}, B.any_of().without(B.SATURATED, B.COSMICRAY), False),
        (
            {"ignore_flags": [8, 16]},
            B.any_of().without(B.SATURATED, B.COSMICRAY),
            False,
        ),
        (
            {"ignore_flags": "SATURATED,COSMICRAY", "flag_name_map": IMAGE_DQ},
            B.parse("* - (SATURATED | COSMICRAY)"),
            False,
        ),
        (
            {"ignore_flags": [8, 16], "flip_bits": True},
            B.SATURATED | B.COSMICRAY,
            False,
        ),
        ({"ignore_flags": "~(8+16)"}, B.SATURATED | B.COSMICRAY, False),
        (
            {"ignore_flags": "~(SATURATED|COSMICRAY)", "flag_name_map": IMAGE_DQ},
            B.parse("SATURATED|COSMICRAY"),
            False,
        ),
        (
            {"ignore_flags": 24, "good_mask_value": True},
            B.any_of().without(B.SATURATED, B.COSMICRAY),
            True,
        ),
    ],
)
def test_migration_equivalents(kwargs, flag, invert):
    """Each replacement in the README's migration table gives the same mask."""
    with pytest.warns(AstropyDeprecationWarning, match="deprecated"):
        expected = bitfield_to_boolean_mask(MIGRATION_VALUES, **kwargs)
    assert_array_equal(
        ImageBitMask.flagged(MIGRATION_VALUES, flag=flag, invert=invert),
        expected,
        err_msg=f"BitMask.flagged does not reproduce bitfield_to_boolean_mask({kwargs})",
    )


# The original tests of this module, as astropy wrote them.
# Every test below issues the deprecation warnings, which the tests above
# check, so each ignores them.
ignore_deprecation = pytest.mark.filterwarnings(
    "ignore::astropy.utils.exceptions.AstropyDeprecationWarning"
)

MAX_INT_TYPE = np.int64
MAX_UINT_TYPE = np.uint64
MAX_UINT_FLAG = np.left_shift(
    MAX_UINT_TYPE(1), MAX_UINT_TYPE(np.iinfo(MAX_UINT_TYPE).bits - 1)
)
MAX_INT_FLAG = np.left_shift(
    MAX_INT_TYPE(1), MAX_INT_TYPE(np.iinfo(MAX_INT_TYPE).bits - 2)
)
SUPER_LARGE_FLAG = 1 << np.iinfo(MAX_UINT_TYPE).bits
EXTREME_TEST_DATA = np.array(
    [
        0,
        1,
        1 + 1 << 2,
        MAX_INT_FLAG,
        ~0,
        MAX_INT_TYPE(MAX_UINT_FLAG),
        1 + MAX_INT_TYPE(MAX_UINT_FLAG),
    ],
    dtype=MAX_INT_TYPE,
)


@pytest.mark.parametrize("flag", [0, -1])
@ignore_deprecation
def test_nonpositive_not_a_bit_flag(flag):
    assert not bitmask._is_bit_flag(n=flag)


@pytest.mark.parametrize(
    "flag", [1, MAX_UINT_FLAG, int(MAX_UINT_FLAG), SUPER_LARGE_FLAG]
)
@ignore_deprecation
def test_is_bit_flag(flag):
    assert bitmask._is_bit_flag(n=flag)


@pytest.mark.parametrize("number", [0, 1, MAX_UINT_FLAG, SUPER_LARGE_FLAG])
@ignore_deprecation
def test_is_int(number):
    assert bitmask._is_int(number)


@pytest.mark.parametrize("number", ["1", True, 1.0])
@ignore_deprecation
def test_nonint_is_not_an_int(number):
    assert not bitmask._is_int(number)


@pytest.mark.parametrize(
    "flag,flip,expected",
    [
        (3, None, 3),
        (3, True, -4),
        (3, False, 3),
        ([1, 2], False, 3),
        ([1, 2], True, -4),
    ],
)
@ignore_deprecation
def test_interpret_valid_int_bit_flags(flag, flip, expected):
    assert bitmask.interpret_bit_flags(bit_flags=flag, flip_bits=flip) == expected


@pytest.mark.parametrize("flag", [None, " ", "None", "Indef"])
@ignore_deprecation
def test_interpret_none_bit_flags_as_None(flag):
    assert bitmask.interpret_bit_flags(bit_flags=flag) is None


@pytest.mark.parametrize(
    "flag,expected",
    [
        ("1", 1),
        ("~-1", ~(-1)),
        ("~1", ~1),
        ("1,2", 3),
        ("1|2", 3),
        ("1+2", 3),
        ("(1,2)", 3),
        ("(1+2)", 3),
        ("~1,2", ~3),
        ("~1+2", ~3),
        ("~(1,2)", ~3),
        ("~(1+2)", ~3),
    ],
)
@ignore_deprecation
def test_interpret_valid_str_bit_flags(flag, expected):
    assert bitmask.interpret_bit_flags(bit_flags=flag) == expected


@pytest.mark.parametrize(
    "flag,expected",
    [
        ("CR", 1),
        ("~CR", ~1),
        ("CR|HOT", 3),
        ("CR,HOT", 3),
        ("CR+HOT", 3),
        (["CR", "HOT"], 3),
        ("(CR,HOT)", 3),
        ("(HOT+CR)", 3),
        ("~HOT,CR", ~3),
        ("~CR+HOT", ~3),
        ("~(HOT,CR)", ~3),
        ("~(HOT|CR)", ~3),
        ("~(CR+HOT)", ~3),
        ("CR | HOT", 3),
        ("CR , HOT", 3),
        ("CR + HOT", 3),
        ("(CR , HOT)", 3),
        ("(HOT + CR)", 3),
        ("~HOT , CR", ~3),
        ("~CR + HOT", ~3),
        ("~(HOT , CR)", ~3),
        ("~(HOT | CR)", ~3),
        ("~(CR + HOT)", ~3),
        (" CR ", 1),
        (" CR , HOT ", 3),
        ("~ CR + HOT ", ~3),
        ("~ ( CR | HOT ) ", ~3),
    ],
)
@ignore_deprecation
def test_interpret_valid_mnemonic_bit_flags(flag, expected):
    flagmap = bitmask.extend_bit_flag_map("DetectorMap", CR=1, HOT=2)

    assert (
        bitmask.interpret_bit_flags(bit_flags=flag, flag_name_map=flagmap) == expected
    )


@pytest.mark.parametrize(
    "flag,flip",
    [
        (None, True),
        (" ", True),
        ("None", True),
        ("Indef", True),
        (None, False),
        (" ", False),
        ("None", False),
        ("Indef", False),
        ("1", True),
        ("1", False),
    ],
)
@ignore_deprecation
def test_interpret_None_or_str_and_flip_incompatibility(flag, flip):
    with pytest.raises(TypeError):
        bitmask.interpret_bit_flags(bit_flags=flag, flip_bits=flip)


@pytest.mark.parametrize("flag", [True, 1.0, [1.0], object])
@ignore_deprecation
def test_interpret_wrong_flag_type(flag):
    with pytest.raises(TypeError):
        bitmask.interpret_bit_flags(bit_flags=flag)


@pytest.mark.parametrize("flag", ["SOMETHING", "1.0,2,3"])
@ignore_deprecation
def test_interpret_wrong_string_int_format(flag):
    with pytest.raises(ValueError):
        bitmask.interpret_bit_flags(bit_flags=flag)


@ignore_deprecation
def test_interpret_duplicate_flag_warning():
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        assert bitmask.interpret_bit_flags([2, 4, 4]) == 6
        assert len(w)
        assert issubclass(w[-1].category, UserWarning)
        assert "Duplicate" in str(w[-1].message)


@pytest.mark.parametrize("flag", [[1, 2, 3], "1, 2, 3"])
@ignore_deprecation
def test_interpret_non_flag(flag):
    with pytest.raises(ValueError):
        bitmask.interpret_bit_flags(bit_flags=flag)


@ignore_deprecation
def test_interpret_allow_single_value_str_nonflags():
    assert bitmask.interpret_bit_flags(bit_flags=str(3)) == 3


@pytest.mark.parametrize(
    "flag",
    ["~", "( )", "(~1,2)", "~(1,2", "1,~2", "1,(2,4)", "1,2+4", "1+4,2", "1|4+2"],
)
@ignore_deprecation
def test_interpret_bad_str_syntax(flag):
    with pytest.raises(ValueError):
        bitmask.interpret_bit_flags(bit_flags=flag)


@ignore_deprecation
def test_bitfield_must_be_integer_check():
    with pytest.raises(TypeError):
        bitmask.bitfield_to_boolean_mask(1.0, 1)


@pytest.mark.parametrize(
    "data,flags,flip,goodval,dtype,ref",
    [
        (EXTREME_TEST_DATA, None, None, True, np.bool_, EXTREME_TEST_DATA.size * [1]),
        (EXTREME_TEST_DATA, None, None, False, np.bool_, EXTREME_TEST_DATA.size * [0]),
        (
            EXTREME_TEST_DATA,
            [1, MAX_UINT_FLAG],
            False,
            True,
            np.bool_,
            [1, 1, 0, 0, 0, 1, 1],
        ),
        (
            EXTREME_TEST_DATA,
            [1, MAX_UINT_FLAG],
            False,
            False,
            np.bool_,
            [0, 0, 1, 1, 1, 0, 0],
        ),
        (
            EXTREME_TEST_DATA,
            [1, MAX_UINT_FLAG],
            True,
            True,
            np.int8,
            [1, 0, 1, 1, 0, 0, 0],
        ),
    ],
)
@ignore_deprecation
def test_bitfield_to_boolean_mask(data, flags, flip, goodval, dtype, ref):
    mask = bitmask.bitfield_to_boolean_mask(
        bitfield=data,
        ignore_flags=flags,
        flip_bits=flip,
        good_mask_value=goodval,
        dtype=dtype,
    )

    assert mask.dtype == dtype
    assert np.all(mask == ref)


@pytest.mark.parametrize("flag", [(4, "flag1"), 8])
@ignore_deprecation
def test_bitflag(flag):
    f = bitmask.BitFlag(flag)
    if isinstance(flag, tuple):
        assert f == flag[0]
        assert f.__doc__ == flag[1]

        f = bitmask.BitFlag(*flag)
        assert f == flag[0]
        assert f.__doc__ == flag[1]

    else:
        assert f == flag


@ignore_deprecation
def test_bitflag_docs2():
    with pytest.raises(ValueError):
        bitmask.BitFlag((1, "docs1"), "docs2")


@pytest.mark.parametrize("flag", [0, 3])
@ignore_deprecation
def test_bitflag_not_pow2(flag):
    with pytest.raises(bitmask.InvalidBitFlag):
        bitmask.BitFlag(flag, "custom flag")


@pytest.mark.parametrize("flag", [0.0, True, "1"])
@ignore_deprecation
def test_bitflag_not_int_flag(flag):
    with pytest.raises(bitmask.InvalidBitFlag):
        bitmask.BitFlag((flag, "custom flag"))


@pytest.mark.parametrize("caching", [True, False])
@ignore_deprecation
def test_basic_map(monkeypatch, caching):
    monkeypatch.setattr(bitmask, "_ENABLE_BITFLAG_CACHING", False)

    class ObservatoryDQMap(bitmask.BitFlagNameMap):
        _not_a_flag = 1
        CR = 1, "cosmic ray"
        HOT = 2
        DEAD = 4

    class DetectorMap(ObservatoryDQMap):
        __version__ = "1.0"
        _not_a_flag = 181
        READOUT_ERR = 16

    assert ObservatoryDQMap.cr == 1
    assert ObservatoryDQMap.cr.__doc__ == "cosmic ray"
    assert DetectorMap.READOUT_ERR == 16


@pytest.mark.parametrize("caching", [True, False])
@ignore_deprecation
def test_extend_map(monkeypatch, caching):
    monkeypatch.setattr(bitmask, "_ENABLE_BITFLAG_CACHING", caching)

    class ObservatoryDQMap(bitmask.BitFlagNameMap):
        CR = 1
        HOT = 2
        DEAD = 4

    DetectorMap = bitmask.extend_bit_flag_map(
        "DetectorMap", ObservatoryDQMap, __version__="1.0", DEAD=4, READOUT_ERR=16
    )

    assert DetectorMap.CR == 1
    assert DetectorMap.readout_err == 16


@pytest.mark.parametrize("caching", [True, False])
@ignore_deprecation
def test_extend_map_redefine_flag(monkeypatch, caching):
    monkeypatch.setattr(bitmask, "_ENABLE_BITFLAG_CACHING", caching)

    class ObservatoryDQMap(bitmask.BitFlagNameMap):
        CR = 1
        HOT = 2
        DEAD = 4

    with pytest.raises(AttributeError):
        bitmask.extend_bit_flag_map(
            "DetectorMap", ObservatoryDQMap, __version__="1.0", DEAD=32
        )

    with pytest.raises(AttributeError):
        bitmask.extend_bit_flag_map(
            "DetectorMap", ObservatoryDQMap, __version__="1.0", DEAD=32, dead=64
        )


@pytest.mark.parametrize("caching", [True, False])
@ignore_deprecation
def test_map_redefine_flag(monkeypatch, caching):
    monkeypatch.setattr(bitmask, "_ENABLE_BITFLAG_CACHING", caching)

    class ObservatoryDQMap(bitmask.BitFlagNameMap):
        _not_a_flag = 8
        CR = 1
        HOT = 2
        DEAD = 4

    with pytest.raises(AttributeError):

        class DetectorMap1(ObservatoryDQMap):
            __version__ = "1.0"
            CR = 16

    with pytest.raises(AttributeError):

        class DetectorMap2(ObservatoryDQMap):
            SHADE = 8
            _FROZEN = 16

        DetectorMap2.novel = 32

    with pytest.raises(AttributeError):
        bitmask.extend_bit_flag_map(
            "DetectorMap", ObservatoryDQMap, READOUT_ERR=16, SHADE=32, readout_err=128
        )


@ignore_deprecation
def test_map_cant_modify_version():
    class ObservatoryDQMap(bitmask.BitFlagNameMap):
        __version__ = "1.2.3"
        CR = 1

    assert ObservatoryDQMap.__version__ == "1.2.3"
    assert ObservatoryDQMap.CR == 1

    with pytest.raises(AttributeError):
        ObservatoryDQMap.__version__ = "3.2.1"


@pytest.mark.parametrize("flag", [0, 3])
@ignore_deprecation
def test_map_not_bit_flag(flag):
    with pytest.raises(ValueError):
        bitmask.extend_bit_flag_map("DetectorMap", DEAD=flag)

    with pytest.raises(ValueError):

        class DetectorMap(bitmask.BitFlagNameMap):
            DEAD = flag


@pytest.mark.parametrize("flag", [0.0, True, "1"])
@ignore_deprecation
def test_map_not_int_flag(flag):
    with pytest.raises(bitmask.InvalidBitFlag):
        bitmask.extend_bit_flag_map("DetectorMap", DEAD=flag)

    with pytest.raises(bitmask.InvalidBitFlag):

        class ObservatoryDQMap(bitmask.BitFlagNameMap):
            CR = flag


@ignore_deprecation
def test_map_access_undefined_flag():
    DetectorMap = bitmask.extend_bit_flag_map("DetectorMap", DEAD=1)

    with pytest.raises(AttributeError):
        DetectorMap.DEAD1

    with pytest.raises(AttributeError):
        DetectorMap["DEAD1"]


@ignore_deprecation
def test_map_delete_flag():
    DetectorMap = bitmask.extend_bit_flag_map("DetectorMap", DEAD=1)

    with pytest.raises(AttributeError):
        del DetectorMap.DEAD1

    with pytest.raises(AttributeError):
        del DetectorMap["DEAD1"]


@ignore_deprecation
def test_map_repr():
    DetectorMap = bitmask.extend_bit_flag_map("DetectorMap", DEAD=1)
    assert repr(DetectorMap) == "<BitFlagNameMap 'DetectorMap'>"


@ignore_deprecation
def test_map_add_flags():
    map1 = bitmask.extend_bit_flag_map("DetectorMap", CR=1)

    map2 = map1 + {"HOT": 2, "DEAD": (4, "a really dead pixel")}
    assert map2.CR == 1
    assert map2.HOT == 2
    assert map2.DEAD.__doc__ == "a really dead pixel"
    assert map2.DEAD == 4

    map2 = map1 + [("HOT", 2), ("DEAD", 4)]
    assert map2.CR == 1
    assert map2.HOT == 2

    map2 = map1 + ("HOT", 2)
    assert map2.CR == 1
    assert map2.HOT == 2

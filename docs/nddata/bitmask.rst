.. _nddata_bitmask:

*********
Bit Masks
*********

Introduction
============

Data often carry an integer array in which each bit records one condition of
the matching element: a saturated pixel, a cosmic ray, a pixel with no data.
A subclass of `~astropy.nddata.BitMask` declares what each bit means. Called on
the class, its methods test and set bits by name in raw integer arrays, and
select elements with readable strings such as
``"(SATURATED | COSMICRAY) &! NODATA"``; an instance holds one such array, and can be the ``mask`` of an
`~astropy.nddata.NDData` object, so that the reason each element is masked
survives slicing, arithmetic and a round trip through a FITS file.

`~astropy.nddata.BitMask` replaces the functions of
:ref:`bitmask_details`, which are deprecated, and the ``flags`` of
`~astropy.nddata.NDDataArray` and `~astropy.nddata.CCDData`.

Declaring a Bit Mask
====================

Subclass `~astropy.nddata.BitMask` and declare the bits as a list of
`~astropy.nddata.BitDef` objects, each giving the bit's name, position and
description:

    >>> import numpy as np
    >>> from astropy.nddata import BitDef, BitMask
    >>> class PixelBitMask(BitMask):
    ...     prefix = "PIXBIT"
    ...     bits = [
    ...         BitDef("NODATA", 0, "Pixel has no data"),
    ...         BitDef("SATURATED", 1, "Pixel is saturated"),
    ...         BitDef("COSMICRAY", 2, "Pixel is affected by a cosmic ray"),
    ...     ]

Positions run from 0 to 63 and are always given explicitly, so each line of
the declaration records one bit of the data model, whatever the order of the
list. A position that no bit declares is reserved, for example to match an
existing table with gaps. Two bits cannot share a name or a position.

.. warning::

    Positions are part of the data model: changing a bit's position changes
    the meaning of every mask already written. Give new bits new positions,
    and retire bits rather than removing them (see `Retiring a Bit`_).

When the class is created, the list becomes ``PixelBitMask.bits``, a
read-only mapping of name to `~astropy.nddata.BitDef`, in position order. The
class describes its bits:

    >>> PixelBitMask.bits["SATURATED"]
    BitDef('SATURATED', 1, 'Pixel is saturated')
    >>> PixelBitMask.bit("SATURATED")
    1
    >>> PixelBitMask.keys()
    ['NODATA', 'SATURATED', 'COSMICRAY']
    >>> PixelBitMask.minimum_dtype()
    <class 'numpy.uint8'>
    >>> PixelBitMask.info(format="table")
    <Table length=3>
     bit  value     name              description            retired
    int64 uint64    str9                 str33                 bool
    ----- ------ --------- --------------------------------- -------
        0      1    NODATA                 Pixel has no data   False
        1      2 SATURATED                Pixel is saturated   False
        2      4 COSMICRAY Pixel is affected by a cosmic ray   False

``minimum_dtype()`` returns the smallest unsigned type that holds every bit;
pass ``signed=True`` for a signed type, which keeps its sign bit free.

The declaration is checked when the class is created, and an invalid one
raises `~astropy.nddata.BitMaskCodingError`:

- Each bit becomes an attribute of the class, so a bit name must be a Python
  identifier of at most 68 characters that does not begin with an underscore,
  and cannot be the name of a `~astropy.nddata.BitMask` attribute or method
  (``flagged``, ``shape``, ``array``, ...).
- ``prefix`` is used for the FITS header keywords (see `FITS Headers`_). It
  must be 1 to 6 characters, each an upper-case letter, digit, hyphen or
  underscore, so that the keywords fit the FITS limit of 8 characters, and it
  cannot be the stem of standard keywords that end in a number, such as
  ``NAXIS`` or ``CTYPE``.

The definition is fixed once the class exists: ``bits``, ``prefix`` and the
bit attributes cannot be reassigned. A subclass extends a mask with
``bits = [*PixelBitMask.bits.values(), BitDef(...)]``; one that declares no
``bits`` keeps its base's.

Retiring a Bit
--------------

A bit that is no longer used keeps its position. Retire it with
``retired=True``, keeping its description:

    >>> class RetiredBitMask(BitMask):
    ...     prefix = "PIXBIT"
    ...     bits = [
    ...         BitDef("NODATA", 0, "Pixel has no data"),
    ...         BitDef("SATURATED", 1, "Pixel is saturated", retired=True),
    ...         BitDef("COSMICRAY", 2, "Pixel is affected by a cosmic ray"),
    ...     ]
    >>> RetiredBitMask.keys()
    ['NODATA', 'COSMICRAY']
    >>> RetiredBitMask.all_keys()
    ['NODATA', 'SATURATED', 'COSMICRAY']
    >>> RetiredBitMask.flagged(np.array([0, 2]))
    array([False,  True])

A retired bit counts when reading, since older files may have it set: it is
tested by ``flagged()`` with no selection and can be named in any selection.
It cannot be set, so it never reaches a new file, but it can be cleared.

Working with Raw Values
=======================

Called on the class, the methods take raw integer values first: a single
integer, an integer array, or anything `numpy.asarray` turns into one. They
return new values of the same type:

    >>> value = np.zeros(4, dtype=PixelBitMask.minimum_dtype())
    >>> value = PixelBitMask.turn_on(value, "SATURATED")
    >>> value[0] = PixelBitMask.turn_on(value[0], "NODATA")
    >>> value
    array([3, 2, 2, 2], dtype=uint8)
    >>> PixelBitMask.flagged(value, flag="NODATA")
    array([ True, False, False, False])
    >>> PixelBitMask.flagged_bits(value[0])
    ['NODATA', 'SATURATED']
    >>> PixelBitMask.turn_off(value, "SATURATED")
    array([1, 0, 0, 0], dtype=uint8)

.. list-table::
    :header-rows: 1
    :widths: 45 55

    * - Method
      - What it does
    * - ``turn_on(array, flag)``, ``turn_off(array, flag)``,
        ``toggle(array, flag)``
      - Set, clear or invert one bit or several, given by name or as a list
        of names.
    * - ``flagged(array, flag=None, invert=False)``
      - True where the selection is met, or where it is not with
        ``invert=True``. ``flag`` is a bit name or a selection string (see
        `Selecting Bits`_); with no ``flag``, tests every declared bit.
    * - ``flagged_bits(value)``
      - The names of the bits set in one value.
    * - ``unpack(array, flag=None)``
      - One boolean array per bit.
    * - ``consolidate(array, flag, consolidated_flag)``
      - Set the bit ``consolidated_flag`` wherever the selection ``flag`` is
        met.
    * - ``undeclared(array)``
      - True where a bit is set that the class does not declare.

Naming a bit that is not declared raises `~astropy.nddata.BitMaskError`, and
so does using a bit that does not fit in the values' integer type, such as bit
9 of a ``uint8`` array.

Selecting Bits
==============

Which elements to select is written as a selection string: a logical
expression over bit names. ``flagged`` takes one as its ``flag``, and so does
``consolidate`` for the selection it tests, and the same string can be kept in
a configuration file or typed at a prompt:

    >>> B = PixelBitMask
    >>> values = np.array([0, 1, 2, 3, 4, 6], dtype=np.uint8)
    >>> [B.flagged_bits(v) for v in values]
    [[], ['NODATA'], ['SATURATED'], ['NODATA', 'SATURATED'], ['COSMICRAY'], ['SATURATED', 'COSMICRAY']]
    >>> B.flagged(values, flag="SATURATED | COSMICRAY")
    array([False, False,  True,  True,  True,  True])
    >>> B.flagged(values, flag="SATURATED & COSMICRAY")
    array([False, False, False, False, False,  True])
    >>> B.flagged(values, flag="(SATURATED | COSMICRAY) &! NODATA")
    array([False, False,  True, False,  True,  True])
    >>> B.flagged(values, flag="* - NODATA")
    array([False, False,  True,  True,  True,  True])

==============  ===================================================
String          Selects elements where
==============  ===================================================
``A``           bit ``A`` is set
``*``           any declared bit is set, retired ones included
``A | B``       at least one term is true
``A & B``       every term is true
``A ^ B``       an odd number of terms is true: for two, exactly one
``S &! T``      ``S`` is met, and no term of ``T`` is true
``S - T``       ``S`` is met, with the bits of ``T`` no longer tested
``(...)``       the expression inside is one term
==============  ===================================================

A term is a bit name, ``*`` or a parenthesized expression, so selections nest:
``"NODATA | (SATURATED & COSMICRAY)"``. A single name is just that bit, as in
``flag="NODATA"`` above. The syntax is deliberately strict, and each rule
turns a likely mistake into an error at the line that makes it:

- **No operator precedence.** An operator may repeat (``"A | B | C"``,
  ``"* - A - B"``), but two different operators cannot be mixed without
  parentheses, so that every string reads the same way to everyone:

      >>> B.flagged(values, flag="SATURATED | COSMICRAY & NODATA")
      Traceback (most recent call last):
          ...
      astropy.nddata.bitmask.BitMaskError: Cannot parse 'SATURATED | COSMICRAY & NODATA': '|' and '&' are mixed without parentheses.  Add parentheses to say which applies first.

- **Names, not values.** Names are case-sensitive, and integers are refused,
  as are the ``~``, ``,`` and ``+`` of the deprecated
  `~astropy.nddata.bitmask.interpret_bit_flags`. ``&!`` is a single token, with
  no space inside it.
- **A selection must be able to select something.** One that cannot, such as
  ``"SATURATED &! SATURATED"``, raises `~astropy.nddata.BitMaskError`, as does
  a bit name the class does not declare.
- **Removing bits works on sets of names.** The left side of ``-`` is ``*``, a
  name, or names joined by ``|``.

Not testing a bit is different from rejecting the elements that have it.
``"* - COSMICRAY"`` removes ``COSMICRAY`` from the bits tested, so an element
with ``COSMICRAY`` and another bit is still selected for the other;
``"* &! COSMICRAY"`` rejects every element that has ``COSMICRAY``, whatever
else is set:

    >>> both = np.array([2, 4, 6], dtype=np.uint8)
    >>> B.flagged(both, flag="* - COSMICRAY")
    array([ True, False,  True])
    >>> B.flagged(both, flag="* &! COSMICRAY")
    array([ True, False, False])

A selection string says which *elements* to test, so it is accepted only where
elements are tested. The methods that change or unpack bits, ``turn_on``,
``turn_off``, ``toggle``, ``unpack`` and the bit ``consolidate`` sets, take a
bit name or a list of names, and refuse a selection string:

    >>> B.consolidate(values, "SATURATED & COSMICRAY", "NODATA")
    array([0, 1, 2, 3, 4, 7], dtype=uint8)
    >>> B.turn_on(values, ["SATURATED", "COSMICRAY"])
    array([6, 7, 6, 7, 6, 6], dtype=uint8)
    >>> B.turn_on(values, "SATURATED | COSMICRAY")
    Traceback (most recent call last):
        ...
    astropy.nddata.bitmask.BitMaskError: 'SATURATED | COSMICRAY' is a selection string, which says which elements to test.  Give the bits to change or unpack as a bit name or a list of names, such as ['SATURATED', 'COSMICRAY'].

``*``, ``&``, ``|`` and ``!`` are special in YAML and in shells, so quote a
selection string wherever it is written:

.. code-block:: yaml

    mask:
      reject: "(* - SATURATED) &! COSMICRAY"

Selectors
---------

Under the hood, a selection string is read into a
`~astropy.nddata.BitSelector`, which can also be built and used directly.
`~astropy.nddata.BitMask.parse` returns the selector a string describes, and
``str(selector)`` gives back a string that parses to an equal selector:

    >>> selector = B.parse("(SATURATED | COSMICRAY) &! NODATA")
    >>> selector
    <PixelBitMask.SATURATED|COSMICRAY: 0b110, none of NODATA: 0b1>
    >>> selector == B.any_of(B.SATURATED, B.COSMICRAY).none_of(B.NODATA)
    True
    >>> str(B.any_of(B.all_of(B.SATURATED, B.COSMICRAY), B.NODATA))
    'NODATA | (SATURATED & COSMICRAY)'

Reading a bit attribute on the class gives a selector for that bit, and the
class's methods combine selectors, one for each operator:

    >>> B.SATURATED
    <PixelBitMask.SATURATED: 0b10>
    >>> B.SATURATED | B.COSMICRAY
    <PixelBitMask.SATURATED|COSMICRAY: 0b110>
    >>> B.all_of(B.SATURATED, B.COSMICRAY)
    <PixelBitMask: SATURATED & COSMICRAY>

=========================  ==========
Method                     String
=========================  ==========
``any_of(...)``            ``A | B``, and ``*`` with no arguments
``all_of(...)``            ``A & B``
``odd_of(...)``            ``A ^ B``
``selector.none_of(...)``  ``S &! T``
``selector.without(...)``  ``S - T``
=========================  ==========

A term given to these methods is a bit name, a selector, or a list of them,
and a selector given as a term is a sub-expression. A selector can be given
as ``flag`` wherever a string can, and a selector that is a plain set of bits,
such as ``B.SATURATED | B.COSMICRAY``, can also name the bits to change.

Bits are compared by name, never by value: a value equals a bit's value only
when no other bit is set, so ``value == 2`` misses every element with a second
flag. For that reason a selector is not an integer, and comparing one with
values raises `TypeError`; ``int(selector)`` gives the combined value if it is
really needed, and ``B.from_value(6)`` builds a selector from one.

Mask Instances
==============

An instance holds an integer array, ``mask.array``, and reads and sets bits by
name:

    >>> mask = PixelBitMask(shape=(2, 3))
    >>> mask.COSMICRAY[0, 0] = True
    >>> mask.turn_on("SATURATED", select=(1, 2))
    >>> mask.array
    array([[4, 0, 0],
           [0, 0, 2]], dtype=uint8)
    >>> mask.COSMICRAY[0, 0]
    np.True_
    >>> mask.flagged_bits((1, 2))
    ['SATURATED']
    >>> mask.flagged(flag="COSMICRAY &! NODATA")
    array([[ True, False, False],
           [False, False, False]])
    >>> mask
    PixelBitMask(shape=(2, 3), dtype=uint8; 2 of 6 flagged; SATURATED: 1, COSMICRAY: 1)

- ``PixelBitMask(array)`` wraps an existing integer array without copying it;
  ``PixelBitMask(shape=...)`` makes a zeroed array of ``minimum_dtype()``; and
  ``PixelBitMask()`` has no array until one is set with ``mask.array = ...``.
- A bit attribute of an instance, such as ``mask.COSMICRAY``, is a
  `~astropy.nddata.BitPlane`: a live view of one bit, which computes nothing
  until it is used. Indexing it tests only the elements selected, and assigning
  to an index sets or clears the bit there. Assigning to the attribute itself
  (``mask.COSMICRAY = selection``) sets the bit where the value is `True` and
  clears it elsewhere.
- Called on an instance, the methods of the class work on ``mask.array``. Those
  that change values do so in place, at the elements ``select`` picks out
  (everywhere if omitted), and return `None`.

Operators
---------

The bit operators ``|``, ``&``, ``^`` and ``~`` work on the bits, and return a
mask of the same class. ``~`` inverts only the declared bits that can be set,
leaving retired and undeclared bits as they are:

    >>> other = PixelBitMask(np.array([[1, 0, 0], [0, 0, 4]], dtype=np.uint8))
    >>> (mask | other).array
    array([[5, 0, 0],
           [0, 0, 6]], dtype=uint8)
    >>> (mask & other).array
    array([[0, 0, 0],
           [0, 0, 0]], dtype=uint8)
    >>> (~mask).array
    array([[3, 7, 7],
           [7, 7, 5]], dtype=uint8)
    >>> np.bitwise_or.reduce(mask, axis=0).array
    array([4, 0, 2], dtype=uint8)
    >>> mask == other
    array([[False,  True,  True],
           [ True,  True, False]])

The operators, their in-place forms (``mask |= other``) and ``==`` take only
masks of the same class: a mask of another class, a boolean array or raw
integers raise `~astropy.nddata.BitMaskError`. ``mask.identical(other)``
compares whole masks. Every other `numpy` function treats a mask as its
integer array, and returns plain arrays: ``np.logical_or(mask, other)``,
``mask + 1`` and ``np.count_nonzero(mask)`` see the integers, as do
``mask.dtype``, ``mask.sum()`` and indexing one element.

Conversion to Arrays
--------------------

A mask has no conversion to an array without a type, since both the integers
and the booleans are plausible answers, so code must say which it means:

    >>> data = np.arange(6.0).reshape(2, 3)
    >>> data[mask.flagged()]
    array([0., 5.])
    >>> data[mask]
    Traceback (most recent call last):
        ...
    astropy.nddata.bitmask.BitMaskError: This PixelBitMask has no conversion to an array without a type.  Use mask.array for the integer values, or mask.flagged() for the flagged elements as booleans.
    >>> np.ma.array(data, mask=mask).sum()
    np.float64(10.0)
    >>> np.asarray(mask, dtype=np.uint16)
    array([[4, 0, 0],
           [0, 0, 2]], dtype=uint16)

- Asked for booleans, as `numpy.ma.array` and `~astropy.utils.masked.Masked`
  ask, a mask gives `True` wherever any bit is set.
- Asked for an integer type, it gives the values; a cast that could lose bits
  raises `~astropy.nddata.BitMaskError`.
- Indexing with a slice returns an instance holding a view.
- There is no ``astype`` or ``reshape``: use ``mask.flagged()`` or
  ``mask.array``.

Undeclared Bits
---------------

A mask given values with bits its class does not declare (a reserved position,
or a bit beyond the last) issues a `~astropy.nddata.BitMaskWarning`, once,
saying how many values are affected and which bits:

    >>> import warnings
    >>> with warnings.catch_warnings(record=True) as caught:
    ...     warnings.simplefilter("always")
    ...     stray = PixelBitMask(np.array([1, 8, 0], dtype=np.uint8))
    >>> print(caught[0].message)
    1 of 3 values have bits set that PixelBitMask does not declare: [3].  flagged() and the other methods ignore them; undeclared() finds them.
    >>> stray.undeclared()
    array([False,  True, False])
    >>> stray.flagged()
    array([ True, False, False])
    >>> np.asarray(stray, dtype=bool)
    array([ True,  True, False])

The check runs when a mask is made from an array, when ``mask.array`` is
replaced, and on integers assigned with ``mask[...] = ...``; raw values given
to the class's methods are not checked. ``flagged()`` and the other methods
test only declared bits, while a conversion to booleans is `True` wherever any
bit is set.

FITS Headers
============

``to_header()`` records the bit definitions as one card per bit, plus a
fingerprint of the names and descriptions:

    >>> from astropy.io import fits
    >>> hdr = PixelBitMask.to_header()
    >>> hdr
    PIXBIT00= 'NODATA  '           / Pixel has no data
    PIXBIT01= 'SATURATED'          / Pixel is saturated
    PIXBIT02= 'COSMICRAY'          / Pixel is affected by a cosmic ray
    PIXBITH = '63aad72ed2471d4d'   / Fingerprint of the bit definitions
    >>> hdu = fits.ImageHDU(data=mask.array, header=hdr, name="MASK")

The keyword is ``prefix`` plus the bit number, always two digits, and the
comment is the description. A retired bit's comment starts with
``[RETIRED]``, and a reserved position has no card. Pass an existing header as
``hdr`` to add the cards to it in place.

When reading a mask back, check its header against the class before using the
values:

    >>> PixelBitMask.validate_header(hdu.header)
    >>> restored = PixelBitMask(hdu.data)

`~astropy.nddata.BitMask.validate_header` raises
`~astropy.nddata.BitMaskError` if the header records no bits for the prefix,
or if any bit's name or position differs from the header's (a bit added,
removed, moved or renamed since the file was written). If
the names all match but the fingerprint does not, a description has changed;
the values can still be read, so it issues a `~astropy.nddata.BitMaskWarning`.
`~astropy.nddata.BitMask.parse_header` returns the recorded definitions as a
dictionary of bit number to name.

Bit Masks in NDData
===================

`~astropy.nddata.NDDataArray` and `~astropy.nddata.CCDData` keep a
`~astropy.nddata.BitMask` instance given as their mask, through slicing and
arithmetic. Any other mask is converted to a boolean array, as before:

    >>> from astropy.nddata import CCDData
    >>> ccd = CCDData(data, unit="adu", mask=mask)
    >>> ccd[1:].mask
    PixelBitMask(shape=(1, 3), dtype=uint8; 1 of 3 flagged; SATURATED: 1)

Arithmetic combines the masks with `~astropy.nddata.mask_or` by default: two
masks of the same class are combined bit by bit, two masks of different
classes as booleans, with a `~astropy.nddata.BitMaskWarning` that the bits
were dropped, and any other pair with `numpy.logical_or`:

    >>> total = ccd.add(CCDData(data, unit="adu", mask=other))
    >>> total.mask.array
    array([[5, 0, 0],
           [0, 0, 6]], dtype=uint8)
    >>> ccd.add(CCDData(data, unit="adu", mask=other), handle_mask=np.logical_or).mask
    array([[ True, False, False],
           [False, False,  True]])

An explicit ``handle_mask`` is done as requested, as the last example shows.
Operations that collapse an axis, such as ``sum`` or ``max``, give a boolean
mask.

``CCDData.write`` writes a `~astropy.nddata.BitMask` mask as its integers,
with the ``to_header()`` cards in the mask extension. Give the class as
``mask_bitmask`` to ``CCDData.read`` to read it back; the header is checked as by
``validate_header``:

    >>> total.write("bitmask_image.fits")
    >>> restored = CCDData.read("bitmask_image.fits", mask_bitmask=PixelBitMask)
    >>> restored.mask.identical(total.mask)
    True

Without ``mask_bitmask``, the mask is read as a boolean array.

Methods of Your Own
===================

A mask class is an ordinary class, so the selections a pipeline uses can be
named as methods alongside the bits:

    >>> class PhotometryBitMask(PixelBitMask):
    ...     def bad_for_photometry(self):
    ...         return self.flagged(flag="NODATA | SATURATED")
    >>> PhotometryBitMask(np.array([0, 2, 4], dtype=np.uint8)).bad_for_photometry()
    array([False,  True, False])

To build a selector in such a method instead, take it from the class,
``type(self)``: on an instance, ``self.NODATA`` is the
`~astropy.nddata.BitPlane` of the bit, not a selector.

Migrating from the Deprecated Functions
=======================================

The functions and classes of :ref:`bitmask_details` are deprecated. A
`~astropy.nddata.BitMask` declares each bit by its position, where a
`~astropy.nddata.bitmask.BitFlagNameMap` declares its value, so the flag
``2**k`` is the bit at position ``k``.

.. list-table::
    :header-rows: 1
    :widths: 50 50

    * - Deprecated
      - Replacement
    * - `~astropy.nddata.bitmask.bitfield_to_boolean_mask`
      - `~astropy.nddata.BitMask.flagged`
    * - `~astropy.nddata.bitmask.interpret_bit_flags`
      - A selection string, given as ``flag``;
        `~astropy.nddata.BitMask.parse` returns the
        `~astropy.nddata.BitSelector` it describes
    * - `~astropy.nddata.bitmask.BitFlagNameMap`,
        `~astropy.nddata.bitmask.extend_bit_flag_map`
      - A `~astropy.nddata.BitMask` subclass
    * - ``flags``, `~astropy.nddata.FlagCollection` and ``hdu_flags``
      - A `~astropy.nddata.BitMask` instance as the mask

``ignore_flags`` names the bits *not* to test, so it becomes ``-`` in a
selection string (``"* - (A | B)"``), and with ``flip_bits=True`` it becomes
the bits to test (``"A | B"``). For example,
``bitfield_to_boolean_mask([9, 10, 73, 217], ignore_flags='1,8,64')`` becomes:

    >>> raw = np.array([9, 10, 73, 217])
    >>> class DQBitMask(BitMask):
    ...     bits = [BitDef(f"BIT{k}", k, f"Flag {2**k}") for k in range(8)]
    >>> DQBitMask.flagged(raw, flag="* - (BIT0 | BIT3 | BIT6)")
    array([False,  True, False,  True])

`~astropy.nddata.BitMask.to_flag_name_map` and
`~astropy.nddata.BitMask.from_flag_name_map` convert a mask class to and from
a `~astropy.nddata.bitmask.BitFlagNameMap`, for code that still needs one.

The deprecated functions are described at the end of this page, in
:ref:`bitmask_details`, until they are removed.

Reference/API
=============

The classes and functions are listed with the rest of `astropy.nddata` in
:doc:`ref_api`.

.. _bitmask_details:

Deprecated: Utility Functions for Handling Bit Masks and Mask Arrays
====================================================================

.. deprecated:: 9.0

    The functions and classes described in this section,
    `~astropy.nddata.bitmask.bitfield_to_boolean_mask`,
    `~astropy.nddata.bitmask.interpret_bit_flags`,
    `~astropy.nddata.bitmask.BitFlagNameMap` and
    `~astropy.nddata.bitmask.extend_bit_flag_map`, are deprecated and will be
    removed in a future version. Use a `~astropy.nddata.BitMask` subclass
    instead; see `Migrating from the Deprecated Functions`_.

..
  The examples below issue the deprecation warnings.

  >>> import warnings
  >>> from astropy.utils.exceptions import AstropyDeprecationWarning
  >>> warnings.simplefilter("ignore", AstropyDeprecationWarning)

It is common to use `bit fields <https://en.wikipedia.org/wiki/Bit_field>`_,
such as integer variables whose individual bits represent some attributes, to
characterize the state of data. For example, Hubble Space Telescope (HST) uses
arrays of bit fields to characterize data quality (DQ) of HST images. See, for
example, DQ field values for `WFPC2 image data (see Table 3.3) <https://www.stsci.edu/files/live/sites/www/files/home/hst/instrumentation/legacy/wfpc2/_documents/wfpc2_dhb.pdf>`_ and `WFC3 image data (see Table 3.3) <https://hst-docs.stsci.edu/wfc3dhb/chapter-3-wfc3-data-calibration/3-3-ir-data-calibration-steps#id-3.3IRDataCalibrationSteps-3.3.1DataQualityInitialization>`_.
As you can see, the meaning assigned to various *bit flags* for the two
instruments is generally different.

Bit fields can be thought of as tightly packed collections of bit flags. Using
`masking <https://en.wikipedia.org/wiki/Mask_(computing)>`_ we can "inspect"
the status of individual bits.

One common operation performed on bit field arrays is their conversion to
boolean masks, for example, by assigning boolean `True` (in the boolean
mask) to those elements that correspond to non-zero-valued bit fields
(bit fields with at least one bit set to ``1``) or, oftentimes, by assigning
`True` to elements whose corresponding bit fields have only *specific fields*
set (to ``1``). This more sophisticated analysis of bit fields can be
accomplished using *bit masks* and the aforementioned masking operation.

The `~astropy.nddata.bitmask` module provides two functions that facilitate
conversion of bit field arrays (i.e., DQ arrays) to boolean masks:
`~astropy.nddata.bitmask.bitfield_to_boolean_mask` converts an input bit
field array to a boolean mask using an input bit mask (or list of individual
bit flags) and `~astropy.nddata.bitmask.interpret_bit_flags` creates a bit mask
from an input list of individual bit flags.

Creating Boolean Masks
----------------------

Overview
^^^^^^^^

`~astropy.nddata.bitmask.bitfield_to_boolean_mask` by default assumes that
all input bit fields that have at least one bit turned "ON" corresponds to
"bad" data (i.e., pixels) and converts them to boolean `True` in the output
boolean mask (otherwise output boolean mask values are set to `False`).

Often, for specific algorithms and situations, some bit flags are okay and
can be ignored. `~astropy.nddata.bitmask.bitfield_to_boolean_mask` accepts
lists of bit flags that *by default must be ignored* in the input bit fields
when creating boolean masks.

Fundamentally, *by default*, `~astropy.nddata.bitmask.bitfield_to_boolean_mask`
performs the following operation:

.. _main_eq:

``(1)    boolean_mask = (bitfield & ~bit_mask) != 0``

(Here ``&`` is bitwise ``and`` while ``~`` is the bitwise ``not``
operation.) In the previous formula, ``bit_mask`` is a bit mask created from
individual bit flags that need to be ignored in the bit field.

Example
~~~~~~~

..
  EXAMPLE START
  Creating Boolean Masks from Bit Field Arrays

.. _table1:

.. table:: Table 1: Examples of Boolean Mask Computations \
           (default parameters and 8-bit data type)

    +--------------+--------------+--------------+--------------+------------+
    | Bit Field    |  Bit Mask    | ~(Bit Mask)  | Bit Field &  |Boolean Mask|
    |              |              |              | ~(Bit Mask)  |            |
    +==============+==============+==============+==============+============+
    |11011001 (217)|01010000 (80) |10101111 (175)|10001001 (137)|   True     |
    +--------------+--------------+--------------+--------------+------------+
    |11011001 (217)|10101111 (175)|01010000 (80) |01010000 (80) |   True     |
    +--------------+--------------+--------------+--------------+------------+
    |00001001 (9)  |01001001 (73) |10110110 (182)|00000000 (0)  |   False    |
    +--------------+--------------+--------------+--------------+------------+
    |00001001 (9)  |00000000 (0)  |11111111 (255)|00001001 (9)  |   True     |
    +--------------+--------------+--------------+--------------+------------+
    |00001001 (9)  |11111111 (255)|00000000 (0)  |00000000 (0)  |   False    |
    +--------------+--------------+--------------+--------------+------------+

..
  EXAMPLE END

Specifying Bit Flags
^^^^^^^^^^^^^^^^^^^^

`~astropy.nddata.bitmask.bitfield_to_boolean_mask` accepts either an integer
bit mask or lists of bit flags. Lists of bit flags will be combined into a
bit mask and can be provided either as a Python list of
**integer bit flag values** or as a comma-separated (or ``+``-separated)
list of integer bit flag values. Consider the bit mask from the first example
in `Table 1 <table1_>`_. In this case ``ignore_flags`` can be set either to:

    - An integer value bit mask 80
    - A Python list indicating individual non-zero
      *bit flag values:* ``[16, 64]``
    - A string of comma-separated *bit flag values or mnemonic names*: ``'16,64'``, ``'CR,WARM'``
    - A string of ``+``-separated *bit flag values or mnemonic names*: ``'16+64'``, ``'CR+WARM'``

Example
~~~~~~~

..
  EXAMPLE START
  Specifying Bit Flags in NDData

To specify bit flags:

    >>> from astropy.nddata import bitmask
    >>> import numpy as np
    >>> bitmask.bitfield_to_boolean_mask(217, ignore_flags=80)
    array(True...)
    >>> bitmask.bitfield_to_boolean_mask(217, ignore_flags='16,64')
    array(True...)
    >>> bitmask.bitfield_to_boolean_mask(217, ignore_flags=[16, 64])
    array(True...)
    >>> bitmask.bitfield_to_boolean_mask(9, ignore_flags=[1, 8, 64])
    array(False...)
    >>> bitmask.bitfield_to_boolean_mask([9, 10, 73, 217], ignore_flags='1,8,64')
    array([False,  True, False,  True]...)

It is also possible to specify the type of the output mask:

    >>> bitmask.bitfield_to_boolean_mask([9, 10, 73, 217], ignore_flags='1,8,64', dtype=np.uint8)
    array([0, 1, 0, 1], dtype=uint8)

In order to use lists of mnemonic bit flags names, one must provide a map,
a subclass of `~astropy.nddata.bitmask.BitFlagNameMap`, that can be
used to map mnemonic names to bit flag values. Normally these maps should be
provided by a third-party package supporting a specific instrument. Each bit
flag in the map may also contain a string comment following the flag value.
In the example below we define a simple mask map:

    >>> from astropy.nddata.bitmask import BitFlagNameMap
    >>> class ST_DQ(BitFlagNameMap):
    ...     CR = 1
    ...     CLOUDY = 4
    ...     RAINY = 8, 'Dome closed'
    ...     HOT = 32
    ...     DEAD = 64
    >>> bitmask.bitfield_to_boolean_mask([9, 10, 73, 217], ignore_flags='CR,RAINY,DEAD',
    ...                                  dtype=np.uint8, flag_name_map=ST_DQ)
    array([0, 1, 0, 1], dtype=uint8)

..
  EXAMPLE END

Using Bit Flags Name Maps
^^^^^^^^^^^^^^^^^^^^^^^^^

..
  EXAMPLE START

In order to allow the use of mnemonic bit flag names to describe the flags
to be taken into consideration or ignored when creating a *boolean* mask, we
use bit flag name maps. These maps perform case-insensitive translation of
mnemonic bit flag names to the corresponding integer value.

Bit flag name maps are subclasses of `~astropy.nddata.bitmask.BitFlagNameMap`
and can be constructed in two ways, either by directly subclassing
`~astropy.nddata.bitmask.BitFlagNameMap`, e.g.,

    >>> from astropy.nddata.bitmask import BitFlagNameMap
    >>> class ST_DQ(BitFlagNameMap):
    ...     CR = 1
    ...     CLOUDY = 4
    ...     RAINY = 8
    ...
    >>> class ST_CAM1_DQ(ST_DQ):
    ...     HOT = 16
    ...     DEAD = 32

or by using the `~astropy.nddata.bitmask.extend_bit_flag_map` class factory:

    >>> from astropy.nddata.bitmask import extend_bit_flag_map
    >>> ST_DQ = extend_bit_flag_map('ST_DQ', CR=1, CLOUDY=4, RAINY=8)
    >>> ST_CAM1_DQ = extend_bit_flag_map('ST_CAM1_DQ', ST_DQ, HOT=16, DEAD=32)

.. note::

    Bit flag values must be integer numbers that are powers of 2.

Once constructed, bit flag values of a map cannot be modified, deleted, or
added. Adding flags to a map is allowed only through subclassing using one of
the two methods shown above or by adding lists of tuples of
the form ``('NAME', value)`` to the class. This will create a new map class
subclassed from the original map but containing the additional flags

    >>> ST_CAM1_DQ = ST_DQ + [('HOT', 16), ('DEAD', 32)]

would result in an equivalent map as in the subclassing or class factory
examples shown above.

Once a bit flag name map was created, the bit flag values can be accessed
either as *case-insensitive* class attributes or keys in a dictionary:

    >>> ST_CAM1_DQ.cloudy
    4
    >>> ST_CAM1_DQ['Rainy']
    8

..
  EXAMPLE END

Modifying the Formula for Creating Boolean Masks
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

`~astropy.nddata.bitmask.bitfield_to_boolean_mask` provides several parameters
that can be used to modify the formula used to create boolean masks.

Inverting Bit Masks
~~~~~~~~~~~~~~~~~~~

Sometimes it is more convenient to be able to specify those bit
flags that *must be considered* when creating the boolean mask, and all other
flags should be ignored.

Example
"""""""

..
  EXAMPLE START
  Inverting Bit Masks in NDData

In `~astropy.nddata.bitmask.bitfield_to_boolean_mask` specifying bit flags that
must be considered when creating the boolean mask can be accomplished by
setting the parameter ``flip_bits`` to `True`. This effectively modifies
`equation (1) <main_eq_>`_ to:

.. _modif_eq2:

``(2)    boolean_mask = (bitfield & bit_mask) != 0``

So, instead of:

    >>> bitmask.bitfield_to_boolean_mask([9, 10, 73, 217], ignore_flags=[1, 8, 64])
    array([False,  True, False,  True]...)

You can obtain the same result as:

    >>> bitmask.bitfield_to_boolean_mask(
    ...     [9, 10, 73, 217], ignore_flags=[2, 4, 16, 32, 128], flip_bits=True
    ... )
    array([False,  True, False,  True]...)

Note however, when ``ignore_flags`` is a comma-separated list of bit flag
values, ``flip_bits`` cannot be set to either `True` or `False`. Instead,
to flip bits of the bit mask formed from a string list of comma-separated
bit flag values, you can prepend a single ``~`` to the list:

    >>> bitmask.bitfield_to_boolean_mask([9, 10, 73, 217], ignore_flags='~2+4+16+32+128')
    array([False,  True, False,  True]...)

..
  EXAMPLE END

Inverting Boolean Masks
~~~~~~~~~~~~~~~~~~~~~~~

Other times, it may be more convenient to obtain an inverted mask in which
flagged data are converted to `False` instead of `True`:

.. _modif_eq3:

``(3)    boolean_mask = (bitfield & ~bit_mask) == 0``

This can be accomplished by changing the ``good_mask_value`` parameter from
its default value (`False`) to `True`.

Example
"""""""

..
  EXAMPLE START
  Inverting Boolean Masks in NDData

To obtain an inverted mask in which flagged data are converted to `False`
instead of `True`:

    >>> bitmask.bitfield_to_boolean_mask([9, 10, 73, 217], ignore_flags=[1, 8, 64],
    ...                                  good_mask_value=True)
    array([ True, False,  True, False]...)

..
  EXAMPLE END

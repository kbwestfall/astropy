# Licensed under a 3-clause BSD style license - see LICENSE.rst
# This module contains tests of a class equivalent to pre-1.0 NDData.


import numpy as np
import pytest
from numpy.testing import assert_array_equal

from astropy import units as u
from astropy.nddata.bitmask import BitDef, BitMask
from astropy.nddata.compat import NDDataArray
from astropy.nddata.nddata import NDData
from astropy.nddata.nduncertainty import StdDevUncertainty
from astropy.utils.exceptions import AstropyDeprecationWarning
from astropy.wcs import WCS

# The flags of NDDataArray and CCDData, FlagCollection and hdu_flags are
# deprecated; the tests of the deprecations themselves check the warnings.
ignore_flags_deprecation = pytest.mark.filterwarnings(
    "ignore:(The flags of NDDataArray|hdu_flags is deprecated"
    "|The FlagCollection class is deprecated)"
    ":astropy.utils.exceptions.AstropyDeprecationWarning"
)

NDDATA_ATTRIBUTES = [
    "mask",
    "flags",
    "uncertainty",
    "unit",
    "shape",
    "size",
    "dtype",
    "ndim",
    "wcs",
    "convert_unit_to",
]


@ignore_flags_deprecation
def test_nddataarray_has_attributes_of_old_nddata():
    ndd = NDDataArray([1, 2, 3])
    for attr in NDDATA_ATTRIBUTES:
        assert hasattr(ndd, attr)


def test_nddata_simple():
    nd = NDDataArray(np.zeros((10, 10)))
    assert nd.shape == (10, 10)
    assert nd.size == 100
    assert nd.dtype == np.dtype(float)


def test_nddata_parameters():
    # Test for issue 4620
    nd = NDDataArray(data=np.zeros((10, 10)))
    assert nd.shape == (10, 10)
    assert nd.size == 100
    assert nd.dtype == np.dtype(float)
    # Change order; `data` has to be given explicitly here
    nd = NDDataArray(meta={}, data=np.zeros((10, 10)))
    assert nd.shape == (10, 10)
    assert nd.size == 100
    assert nd.dtype == np.dtype(float)
    # Pass uncertainty as second implicit argument
    data = np.zeros((10, 10))
    uncertainty = StdDevUncertainty(0.1 + np.zeros_like(data))
    nd = NDDataArray(data, uncertainty)
    assert nd.shape == (10, 10)
    assert nd.size == 100
    assert nd.dtype == np.dtype(float)
    assert nd.uncertainty == uncertainty


def test_nddata_conversion():
    nd = NDDataArray(np.array([[1, 2, 3], [4, 5, 6]]))
    assert nd.size == 6
    assert nd.dtype == np.dtype(int)


@pytest.mark.parametrize(
    "flags_in",
    [
        np.array([True, False]),
        np.array([1, 0]),
        [True, False],
        [1, 0],
        np.array(["a", "b"]),
        ["a", "b"],
    ],
)
@ignore_flags_deprecation
def test_nddata_flags_init_without_np_array(flags_in):
    ndd = NDDataArray([1, 1], flags=flags_in)
    assert (ndd.flags == flags_in).all()


@pytest.mark.parametrize("shape", [(10,), (5, 5), (3, 10, 10)])
@ignore_flags_deprecation
def test_nddata_flags_invalid_shape(shape):
    with pytest.raises(ValueError) as exc:
        NDDataArray(np.zeros((10, 10)), flags=np.ones(shape))
    assert exc.value.args[0] == "dimensions of flags do not match data"


@ignore_flags_deprecation
def test_convert_unit_to():
    # convert_unit_to should return a copy of its input
    d = NDDataArray(np.ones((5, 5)))
    d.unit = "km"
    d.uncertainty = StdDevUncertainty(0.1 + np.zeros_like(d))
    # workaround because zeros_like does not support dtype arg until v1.6
    # and NDData accepts only bool ndarray as mask
    tmp = np.zeros_like(d.data)
    d.mask = np.array(tmp, dtype=bool)
    d1 = d.convert_unit_to("m")
    assert np.all(d1.data == np.array(1000.0))
    assert np.all(d1.uncertainty.array == 1000.0 * d.uncertainty.array)
    assert d1.unit == u.m
    # changing the output mask should not change the original
    d1.mask[0, 0] = True
    assert d.mask[0, 0] != d1.mask[0, 0]
    d.flags = np.zeros_like(d.data)
    d1 = d.convert_unit_to("m")


# check that subclasses can require wcs and/or unit to be present and use
# _arithmetic and convert_unit_to
class SubNDData(NDDataArray):
    """
    Subclass for test initialization of subclasses in NDData._arithmetic and
    NDData.convert_unit_to
    """

    def __init__(self, *arg, **kwd):
        super().__init__(*arg, **kwd)
        if self.unit is None:
            raise ValueError("Unit for subclass must be specified")
        if self.wcs is None:
            raise ValueError("WCS for subclass must be specified")


def test_init_of_subclass_in_convert_unit_to():
    data = np.ones([10, 10])
    arr1 = SubNDData(data, unit="m", wcs=WCS(naxis=2))
    result = arr1.convert_unit_to("km")
    np.testing.assert_array_equal(arr1.data, 1000 * result.data)


# Test for issue #4129:
@ignore_flags_deprecation
def test_nddataarray_from_nddataarray():
    ndd1 = NDDataArray(
        [1.0, 4.0, 9.0], uncertainty=StdDevUncertainty([1.0, 2.0, 3.0]), flags=[0, 1, 0]
    )
    ndd2 = NDDataArray(ndd1)
    # Test that the 2 instances point to the same objects and aren't just
    # equal; this is explicitly documented for the main data array and we
    # probably want to catch any future change in behavior for the other
    # attributes too and ensure they are intentional.
    assert ndd2.data is ndd1.data
    assert ndd2.uncertainty is ndd1.uncertainty
    assert ndd2.flags is ndd1.flags
    assert ndd2.meta == ndd1.meta


# Test for issue #4137:
def test_nddataarray_from_nddata():
    ndd1 = NDData([1.0, 4.0, 9.0], uncertainty=StdDevUncertainty([1.0, 2.0, 3.0]))
    ndd2 = NDDataArray(ndd1)

    assert ndd2.data is ndd1.data
    assert ndd2.uncertainty is ndd1.uncertainty
    assert ndd2.meta == ndd1.meta


class PixelBitMask(BitMask):
    """A two-bit mask for the tests of BitMask masks."""

    bits = [
        BitDef("SATURATED", 0, "Pixel is saturated"),
        BitDef("COSMICRAY", 1, "Pixel is affected by a cosmic ray"),
    ]


def _pixel_mask():
    """
    Return a 2x3 mask with one bit set in each of two pixels.

    Returns
    -------
    PixelBitMask
        The mask.
    """
    mask = PixelBitMask(shape=(2, 3))
    mask.SATURATED[0, 1] = True
    mask.COSMICRAY[1, 2] = True
    return mask


def test_bitmask_mask_is_kept():
    mask = _pixel_mask()
    ndd = NDDataArray(np.ones((2, 3)), mask=mask)
    assert ndd.mask is mask, "A BitMask instance is kept as the mask, not converted"


def test_integer_mask_is_converted_to_bool():
    ndd = NDDataArray(np.ones(3), mask=np.array([0, 2, 0]))
    assert_array_equal(
        ndd.mask,
        [False, True, False],
        err_msg="An integer array is converted to booleans, non-zero being True",
    )


def test_bitmask_mask_without_array_is_refused():
    with pytest.raises(ValueError, match="PixelBitMask given as the mask has no array"):
        NDDataArray(np.ones(3), mask=PixelBitMask())


def test_bitmask_mask_of_wrong_shape_is_refused():
    with pytest.raises(ValueError, match=r"dimensions of mask \(2, 3\) and data"):
        NDDataArray(np.ones(3), mask=_pixel_mask())


def test_bitmask_mask_is_sliced():
    ndd = NDDataArray(np.ones((2, 3)), mask=_pixel_mask())
    sliced = ndd[1:, 1:]
    assert isinstance(sliced.mask, PixelBitMask), "Slicing keeps the mask class"
    assert_array_equal(
        sliced.mask.array,
        [[0, 2]],
        err_msg="Slicing keeps the bits of the selected pixels",
    )


def test_bitmask_mask_as_numpy_masked_array():
    ndd = NDDataArray(np.arange(6.0).reshape(2, 3), mask=_pixel_mask())
    masked = np.ma.array(ndd.data, mask=ndd.mask)
    assert_array_equal(
        masked.mask,
        [[False, True, False], [False, False, True]],
        err_msg="A pixel with any bit set is masked in a numpy masked array",
    )
    assert_array_equal(
        np.asanyarray(ndd).mask,
        masked.mask,
        err_msg="NDDataArray converts to a masked array with the same mask",
    )


def test_bitmask_mask_survives_copies():
    mask = _pixel_mask()
    ndd = NDDataArray(np.ones((2, 3)), mask=mask, unit="m")
    for other in (NDDataArray(ndd), ndd.convert_unit_to("km")):
        assert isinstance(other.mask, PixelBitMask), "The mask class is kept"
        assert other.mask.identical(mask), "The bits are kept"


def test_flags_are_deprecated():
    with pytest.warns(AstropyDeprecationWarning, match="flags of NDDataArray") as w:
        ndd = NDDataArray([1, 2], flags=np.array([0, 1]))
    assert len(w) == 1, "Giving flags= warns once"
    with pytest.warns(AstropyDeprecationWarning, match="flags of NDDataArray"):
        ndd.flags
    with pytest.warns(AstropyDeprecationWarning, match="flags of NDDataArray"):
        ndd.flags = np.array([1, 0])


def test_flags_copied_from_nddataarray_do_not_warn(recwarn):
    with pytest.warns(AstropyDeprecationWarning, match="flags of NDDataArray"):
        ndd = NDDataArray([1, 2], flags=np.array([0, 1]))
    NDDataArray(ndd)
    assert len(recwarn) == 0, "Flags carried over from an NDDataArray do not warn"

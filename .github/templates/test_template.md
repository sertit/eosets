# Test File Template

## Overview
[Provide a brief overview of the test file. What does it test?]

## Test Structure

⚠️ **AI Risk:** Test cases **must** cover edge cases (e.g., non-contiguous mosaics, mismatched constellations, geometry check failures). AI may generate overly simplistic tests.

### 1. Imports
```python
from __future__ import annotations

import pytest

from eoreader.reader import Reader
from eosets import Mosaic, Pair, Series
from eosets.set import GeometryCheck
```

### 2. Fixtures
```python
@pytest.fixture
def mosaic():
    return Mosaic(
        products=[...],
        geometry_check=GeometryCheck.FOOTPRINT,
    )
```

### 3. Test Cases
#### Test Case 1: [Test Name]
- **Purpose:** [Describe what this test validates]
- **Input:** [Describe input data or conditions]
- **Expected Output:** [Describe expected result]
- **Code:**
```python
def test_[test_name](mosaic):
    # Load bands
    bands = mosaic.load([RED, GREEN, BLUE])

    # Assertions
    assert RED in bands
    assert bands[RED].shape == (expected_h, expected_w)
```

#### Test Case 2: [Edge Case]
- **Purpose:** [Describe edge case]
- **Input:** [Describe edge case input]
- **Expected Output:** [Describe expected behavior]
- **Code:**
```python
def test_[edge_case](mosaic):
    # ...
```

## Edge Cases to Consider
- [ ] Non-contiguous products (Mosaic)
- [ ] Mismatched constellations (Pair, Series)
- [ ] Geometry check failure (FOOTPRINT vs EXTENT)
- [ ] Window loading (subset of the full product)
- [ ] Default pixel size (COARSEST vs MOST_RES)
- [ ] Alignment methods (FIRST, LAST, MEAN, CUSTOM, EXTERNAL)
- [ ] Dask mode (EOREADER_USE_DASK=1)

## Notes
[Any additional notes about the test implementation]

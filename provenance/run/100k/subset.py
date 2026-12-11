"""Copy the first requested prefix, reusing the source's encoded VCF Zarr chunks."""
from concurrent.futures import ThreadPoolExecutor
from itertools import product
from pathlib import Path
import argparse
import shutil

import numpy as np
import zarr

root = Path(__file__).resolve().parents[2]
parser = argparse.ArgumentParser()
parser.add_argument("--size", choices=["10k", "100k"], default="100k")
size = parser.parse_args().size
count = int(size[:-1]) * 1000
src = root / ("chr2_first_100k.vcz" if size == "10k" else "chr2_short_arm.vcz")
dst = root / "run" / size / "section.partial.vcz"
final = root / f"chr2_first_{size}.vcz"
source = zarr.open_group(str(src), mode="r")
target = zarr.open_group(str(dst), mode="w")
target.attrs.update(source.attrs.asdict())
with ThreadPoolExecutor(max_workers=4) as pool:
    for name, array in source.arrays():
        dims = array.attrs["_ARRAY_DIMENSIONS"]
        shape = list(array.shape)
        if dims[0] == "variants":
            assert count % array.chunks[0] == 0
            shape[0] = count
        if name == "region_index":
            index = array[:]
            index = index[index[:, 0] < count // source["variant_position"].chunks[0]]
            assert index[:, -1].sum() == count
            shape[0] = len(index)
        (dst / name).mkdir()
        for meta in [".zarray", ".zattrs"]:
            shutil.copyfile(src / name / meta, dst / name / meta)
        out = target[name]
        if tuple(shape) != array.shape:
            out.resize(shape)
        if name == "region_index":
            out[:] = index
            continue
        def copy_chunk(coords):
            key = ".".join(map(str, coords))
            shutil.copyfile(src / name / key, dst / name / key)
        list(pool.map(copy_chunk, product(*(range(n) for n in out.cdata_shape))))
zarr.consolidate_metadata(str(dst))
positions = target["variant_position"][:]
np.testing.assert_array_equal(positions, source["variant_position"][:count])
assert target["call_genotype"].shape == (count, 19035, 2)
dst.rename(final)
print(f"{final}: {count} variants, positions {positions[0]} through {positions[-1]}")

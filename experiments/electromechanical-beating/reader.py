"""Read-only adapter: exact read_trajectory and TrajectoryView extracted from Sollab 7d18b5a / 92d530a. No Windows toolchain imports."""
from pathlib import Path
import numpy as np
from scipy.io import loadmat

def read_trajectory(mat_path):
    mat = loadmat(mat_path, chars_as_strings=False)
    assert "".join(mat["Aclass"][-1]).strip() == "binTrans", f"Expected binTrans MAT: {mat_path}"
    index = dict(zip(["".join(c).strip() for c in mat["name"].T], mat["dataInfo"][:2].T, strict=True))
    time = mat["data_2"][0].astype(float)
    def read(name):
        t, r = index[name]
        v = mat[f"data_{t}"][abs(r) - 1].astype(float) * np.sign(r)
        return np.broadcast_to(v[:1] if t == 1 else v, time.shape)
    return time, read


class TrajectoryView:
    """Thin channel reader over native_run.read_trajectory with explicit missing-channel errors."""

    def __init__(self, mat_path: Path | str):
        self.path = Path(mat_path)
        self.time, self._read = read_trajectory(self.path)
        self.n = int(self.time.size)

    def read(self, name: str) -> np.ndarray:
        try:
            arr = np.asarray(self._read(name), dtype=float)
        except KeyError as exc:
            raise KeyError(f"Missing or unexported MAT channel {name!r} in {self.path.name}") from exc
        if not np.all(np.isfinite(arr)):
            raise ValueError(f"Non-finite sample(s) in channel {name!r} in {self.path.name}")
        return arr

    def has(self, name: str) -> bool:
        try:
            self._read(name)
            return True
        except KeyError:
            return False

    def vec2(self, prefix: str, keys: tuple[str, str] = ("x", "y")) -> np.ndarray:
        return np.vstack((self.read(f"{prefix}.{keys[0]}"), self.read(f"{prefix}.{keys[1]}")))



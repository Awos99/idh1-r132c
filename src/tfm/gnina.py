"""Running gnina, and reading what it returns.

gnina is a binary, not a PyPI package, so ``uv`` cannot lock it. It is located
at run time and its version is recorded into the run log from the binary
itself, because a docking result is attributable to a build or it is not
reproducible.

**The box is always centred on the origin.** gnina's search box is
axis-aligned, and nine of the twelve regions are rotated cubes, so the
receptor is written once per region in that region's own frame (see
``tfm.frames``). In that frame the box is axis-aligned and centred on the
origin by construction, which is the whole reason the frame change exists.

**Poses come back in the region frame.** Nothing here converts them: that is
``tfm.frames.from_region``, applied by the caller, deliberately, so the step
is visible in the pipeline rather than hidden in a helper.
"""

from __future__ import annotations

import os
import shutil
import subprocess
from dataclasses import dataclass, field
from pathlib import Path

#: SD tags gnina writes on each pose. Both scorings are kept: they disagree,
#: and which one drives the ranking is a decision the results chapter has to
#: defend rather than one to settle silently here.
SCORE_TAGS = {
    "minimizedAffinity": "vina_kcal_per_mol",
    "CNNscore": "cnn_score",
    "CNNaffinity": "cnn_affinity",
    "CNN_VS": "cnn_vs",
    # The tag gnina writes is CNNaffinity_variance, not CNNvariance. The
    # wrong name here meant read_poses silently returned no variance at all:
    # HasProp was simply false, so there was nothing to notice.
    "CNNaffinity_variance": "cnn_variance",
}


class GninaMissing(RuntimeError):
    """gnina could not be found. Raised rather than silently skipping."""


@dataclass
class Gnina:
    """A located gnina, and how to call it.

    Three ways to find it, in order, so the same pipeline runs on Colab (where
    the binary is installed into the session), on a rented GPU box, and on a
    laptop under Docker, without a branch in any calling script:

    1. ``$GNINA`` pointing at a binary
    2. ``gnina`` on the PATH
    3. a Docker image, which is how a machine with no CUDA runs it at all
    """

    binary: str | None = None
    docker_image: str | None = None
    version: str = ""
    mounts: list[Path] = field(default_factory=list)

    @classmethod
    def locate(cls, docker_image: str | None = None) -> "Gnina":
        env = os.environ.get("GNINA")
        if env and Path(env).exists():
            return cls(binary=env)._with_version()
        found = shutil.which("gnina")
        if found:
            return cls(binary=found)._with_version()
        if docker_image and shutil.which("docker"):
            probe = subprocess.run(["docker", "info"],
                                   capture_output=True, text=True)
            if probe.returncode == 0:
                return cls(docker_image=docker_image)._with_version()
            raise GninaMissing(
                "docker is installed but its daemon is not running, and gnina "
                "is not on the PATH. Start Docker Desktop, or set $GNINA.")
        raise GninaMissing(
            "gnina was not found. Set $GNINA to the binary, put it on the "
            "PATH, or start Docker so the container can be used. On Colab it "
            "is installed into the session by the setup cell.")

    def _with_version(self) -> "Gnina":
        try:
            out = subprocess.run(self._prefix() + ["--version"],
                                 capture_output=True, text=True, timeout=120)
            self.version = (out.stdout or out.stderr).strip().splitlines()[0]
        except Exception as exc:                      # noqa: BLE001
            self.version = f"unknown ({exc})"
        return self

    def _prefix(self) -> list[str]:
        if self.binary:
            return [self.binary]
        return ["docker", "run", "--rm", "-i",
                *sum(([f"-v{p}:{p}"] for p in self.mounts), []),
                self.docker_image, "gnina"]

    def dock(self, receptor: Path, ligand: Path, out: Path, box: dict,
             *, exhaustiveness: int, num_modes: int, seed: int,
             cnn_scoring: str = "rescore", cpu: int | None = None,
             extra: list[str] | None = None,
             timeout_s: int = 3600) -> dict:
        """One docking run. Returns what was done, for the log.

        ``box`` comes from ``tfm.frames.box_for_gnina`` and is centred on the
        origin: the receptor has already been rotated so that it is.
        """
        self.mounts = sorted({receptor.parent.resolve(),
                              ligand.parent.resolve(),
                              out.parent.resolve()})
        cmd = self._prefix() + [
            "-r", str(receptor), "-l", str(ligand), "-o", str(out),
            "--center_x", f"{box['center_x']}",
            "--center_y", f"{box['center_y']}",
            "--center_z", f"{box['center_z']}",
            "--size_x", f"{box['size_x']}",
            "--size_y", f"{box['size_y']}",
            "--size_z", f"{box['size_z']}",
            "--exhaustiveness", str(exhaustiveness),
            "--num_modes", str(num_modes),
            "--seed", str(seed),
            "--cnn_scoring", cnn_scoring,
        ]
        if cpu:
            cmd += ["--cpu", str(cpu)]
        cmd += extra or []

        proc = subprocess.run(cmd, capture_output=True, text=True,
                              timeout=timeout_s)
        return {
            "command": " ".join(cmd),
            "returncode": proc.returncode,
            "stdout": proc.stdout,
            "stderr": proc.stderr,
            "ok": proc.returncode == 0 and out.exists(),
        }


def read_poses(path: Path):
    """Poses from a gnina output SDF, best first, with their scores.

    Returns ``(mol, scores)`` pairs. Hydrogens are kept: gnina writes them and
    removing them here would change what a later RMSD is computed on.
    """
    from rdkit import Chem

    supplier = Chem.SDMolSupplier(str(path), removeHs=False, sanitize=True)
    out = []
    for i, mol in enumerate(supplier):
        if mol is None:
            continue
        scores = {}
        for tag, name in SCORE_TAGS.items():
            if mol.HasProp(tag):
                try:
                    scores[name] = float(mol.GetProp(tag))
                except ValueError:
                    scores[name] = mol.GetProp(tag)
        scores["rank"] = i + 1
        out.append((mol, scores))
    return out

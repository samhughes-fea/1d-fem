# Silence deprecated [Modal] / legacy [Type] parser warnings unless a test clears this.
import os

os.environ.setdefault("FEM_SILENCE_LEGACY_SIMULATION_SETTINGS_WARNINGS", "1")
# Check the formulation cache's shape functions strictly in every test run, local or CI.
os.environ.setdefault("FEM_FORMULATION_CACHE_STRICT_SHAPE", "1")

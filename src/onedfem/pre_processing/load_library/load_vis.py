"""Plot the tidal benchmark's load profiles against the radius, 0.1 m of hub included. Run from the repository root."""

from onedfem.pre_processing.load_library import plot_load_profiles

if __name__ == "__main__":
    plot_load_profiles(hub_radius=0.1)

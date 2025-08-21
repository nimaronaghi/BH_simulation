import numpy as np

# Physical constants
G = 6.67430e-11  # gravitational constant (m^3 kg^-1 s^-2)
c = 299792458.0  # speed of light (m s^-1)

class BlackHole:
    """Simple representation of a non-rotating (Schwarzschild) black hole."""
    def __init__(self, mass: float):
        self.mass = mass
        self.rs = 2 * G * mass / c**2  # Schwarzschild radius

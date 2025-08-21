"""Generate a demo image of gravitational lensing around a black hole."""

from black_hole import BlackHole
from ray_tracing import render
import matplotlib.pyplot as plt

bh = BlackHole(5e30)  # ~25 solar masses
img = render(bh, grid_size=512, fov=8.0)

plt.imshow(img, cmap='inferno')
plt.axis('off')
plt.tight_layout()
plt.savefig('demo.png', dpi=150, bbox_inches='tight', pad_inches=0)

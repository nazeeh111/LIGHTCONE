"""A normal Python program. Run with python -m examples.notebook."""

import numpy as np

from lightcone import Heat, WaveWorld

heater = np.zeros((65, 65, 65), dtype=int)
heater[30:32, 28:35, 28:35] = 12
slab = Heat(heater.shape, 4, heater)
temperature, patch, steps = slab.solve((32, 32, 32), 1e-5)
print(temperature.report())

room = WaveWorld((45, 49, 47), [(13, 23, 24), (25, 23, 24)], steps=50)
compiled = room.compile()
signal = np.zeros((50, 2))
signal[0, 0] = 1.0
springs = np.linspace(0, 0.6, 1024)
stiffness = np.zeros((1, 2, len(springs)))
stiffness[0, 1] = springs
futures = compiled.solve(signal, stiffness, workers=4)
best = int(np.argmax(np.sum(futures[:, 1, :] ** 2, axis=0)))
check = room.direct(signal, stiffness[0, :, best])
np.testing.assert_allclose(check, futures[:, :, best], atol=1e-10)
print("Best spring in this sweep", springs[best])

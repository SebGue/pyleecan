# Change a machine

Start from a machine of the library (or one of yours, `load("my_machine.json")`), copy it, change its
dimensions or materials, check it and save it.

```python
from pyleecan import load_machine, load_material

machine = load_machine("Toyota_Prius").model_copy(deep=True)
stator = machine.stator
print(stator.slot.comp_height(lam=stator))  # Height of the slot [m]

stator.slot.H2 *= 1.1  # Deeper slots
stator.mat_type = load_material("M270-35A")  # Another lamination steel
print(stator.slot.comp_surface_active(lam=stator))  # Winding area of a slot [m²]
```

## Check

`machine.check()` checks the dimensions of each part against each other (a slot opening `W0` not wider than
the slot `W1`...). It runs before each simulation; call it after a change to find a wrong value at once:

```python
from pyleecan.errors import SlotCheckError

wrong = machine.model_copy(deep=True)
wrong.stator.slot.W0 = 0.01  # Wider than W1
try:
    wrong.check()
except SlotCheckError as error:
    print(error)  # You must have W0 <= W1
```

The schematics of a slot show the meaning of its dimensions: `SlotW11().plot_schematics()`.

## Plot and save

```python
machine.plot()  # Cross section
machine.save("my_prius.json")
```

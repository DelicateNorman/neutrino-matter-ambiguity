from check import np, v, profile, probabilities
import matplotlib.pyplot as plt

plt.rcParams.update(
    {
        "font.size": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.titleweight": "bold",
        "axes.titlecolor": "#16304a",
    }
)
fig, (a, b) = plt.subplots(1, 2, figsize=(9.2, 3.15), layout="constrained")
x = np.linspace(0, 1, 251)
a.plot(x, [v] * len(x), color="#ba5b24", label="constant")
a.plot(x, [profile(t) for t in x], color="#00685e", lw=2.2, label="transformed")
a.set(
    xlabel="Path coordinate x",
    ylabel="Matter potential",
    xlim=(0, 1),
    ylim=(2.202, 2.234),
)
a.set_title("A   Different densities", loc="left")
a.legend(frameon=False, loc="lower left", bbox_to_anchor=(0.08, 0.49))
k = np.linspace(-2, -1, 151)
for c, col in [(0, "#16304a"), (0.001, "#00685e"), (0.002, "#ba5b24")]:
    gap = probabilities(k, c, profile) - probabilities(k, c, lambda x: v)
    b.plot(k, gap * 1e6, color=col, lw=2, label=f"c = {c:g}")
b.set(
    xlabel="Signed frequency k",
    ylabel=r"Probability difference  ($10^{-6}$)",
    xlim=(-2, -1),
)
b.set_title("B   Breaking the ambiguity", loc="left")
b.legend(frameon=False, loc="best")
for ax in (a, b):
    ax.grid(axis="y", color="#dbe4e5")
    ax.set_axisbelow(True)
fig.savefig("profiles.png", dpi=210)

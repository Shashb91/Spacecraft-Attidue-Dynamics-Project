"""Draws all the images of the README in the folder "images".

    pip install -r requirements.txt
    python make_images.py

It needs Python 3.10 or later and gcc.
"""

import sys

sys.dont_write_bytecode = True

import animation
import params
import plots
import simulation


def main():
    folder = params.ROOT / "images"
    folder.mkdir(exist_ok=True)
    print("Running the simulation...")
    sim, field = simulation.run()
    last = sim["t"] >= 8 * params.T
    print(f"End of detumbling: {sim['t_det']:.0f} s, start of targeting: {sim['t_p3']:.0f} s")
    print(
        f"Last 2 orbits: pointing error {sim['err'][last].max():.2f} deg, rate error {sim['rate_err'][last].max():.2e} rad/s"
    )
    print("Drawing the plots...")
    plots.draw_all(sim, field, folder)
    print("Drawing the animation...")
    animation.make_gif(sim, folder / "mission.gif")
    print(f"Done: {folder}")


if __name__ == "__main__":
    main()

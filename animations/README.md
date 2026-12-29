# Animations

Films and stills of the black holes of IHD, made from the same equations and code as the notebooks. Each entry says what is computed, what is drawn to scale and what is symbolic.

**Start with the [reel](reel/ihd_reel.mp4)** (3 min 24 s), which joins eight of the films.

| Film | Length |
|---|---|
| [Two black holes become one](merger/merger.mp4) | 14 s |
| [The spinning remnant](kerr_remnant/kerr_remnant.mp4) | 10 s |
| [What a camera would see](kerr_shadow/kerr_shadow.mp4) | 24 s |
| [The well with spin](well_spin/well_spin.mp4) | 13 s |
| [The wave on the well](well_wave/well_wave.mp4) | 12 s |
| [A wave falls in and echoes](echo_well/echo_well.mp4) | 24 s |
| [How a deposit spreads](spread/spread.mp4) | 10 s |
| [The echo against the data](echo_data/echo_data.mp4) | 35 s |
| [Evaporation in levels](evaporation/evaporation.mp4) | 35 s |
| [The energy floor through cosmic history](floor_history/floor_history.mp4) | 31 s |

## Films and stills

### A wave falls into the well and comes back as echoes

![poster](echo_well/echo_well_poster.png)

- **Film:** [`echo_well.mp4`](echo_well/echo_well.mp4), 24 s. Made by `simulate.py` then `render.py`.
- **What is computed.** The wave equation on a non-spinning black hole of 62.7 solar masses with the film stack of Revision 16.1, solved in time: ψ_tt − ψ_xx + V·ψ + Σ y_j·δ(x − x_j)·ψ_t = 0. The barrier is the ℓ = 2 potential. There are 29 films, at 106.07 to 134.07 bits of blueshift, each half as strong as the one above. The floor absorbs.
- **Check.** The first echo reaches the observer at t = 828 GM/c³; twice the depth of the outermost film plus the travel outside predicts 824.
- **Not to scale.** The film strength is y₀ = 0.5, chosen so the echoes can be seen. The searches allow at most about 0.1 to 0.5 (`notebooks/revision-analysis/ECHO_SEARCH_V2.md`). The horizontal axis is depth in bits inside the barrier and distance in GM/c² outside it.
- **No spin.** The real remnant spins at 0.68; this picture is the non-spinning case, which the one-dimensional solver treats exactly.

### A cutaway of the well

![cutaway](well_anatomy/well_anatomy.png)

- **Still:** `well_anatomy.png`. Made by `build_scene.py` in Blender.
- **To scale.** Above the barrier the surface is the true embedding of the equatorial plane (Flamm's paraboloid), with the light ring at 3 GM/c². Below it the tube keeps the horizon's radius, which is right: the sphere does not shrink on the way down.
- **Not to scale.** The tube's length is depth in bits of blueshift, not distance. The first 100 bits are drawn short and the last 34 enlarged. In metres the whole stack lies within 10⁻²⁶ m of the horizon.
- **Symbolic.** The cells on the films: in the model each film's cells are twice as wide as those of the film below, and the floor has 10⁸¹ of them. Brightness stands for temperature (hotter deeper) and opacity for strength (stronger higher).
- **No spin**, as above.

### The spinning remnant

![remnant](kerr_remnant/kerr_remnant.png)

- **Still and film:** `kerr_remnant.png`, [`kerr_remnant.mp4`](kerr_remnant/kerr_remnant.mp4) (10 s). Made by `orbits.py` then `build_scene.py`.
- **To scale**, in units of GM/c² (92.6 km for 62.7 solar masses, spin 0.68): the horizon (345 km across at the equator), the ergosphere, and five orbits of trapped light integrated in `orbits.py` (Teo 2003), from the light ring that turns with the spin at 2.05 to the one against it at 3.71. Lengths use the oblate coordinates in which the geometry is usually written.
- **Timing.** The horizon turns 101 times a second. The film slows it 675 times, and the light moves at the matching slowed rate in the time of a distant observer.
- **Computed.** Brightness on the horizon follows the share of angular momentum each latitude carries; half lies within 19° of the equator (checked: 0.493).
- **Symbolic.** The stripes on the horizon only make the turning visible.
- **Not shown.** The film stack and the floor lie within 10⁻²⁶ m of the horizon and turn with it; at this scale they cannot be drawn.

### The cutaway with the solver's wave running on it

![well wave](well_wave/well_wave_poster.png)

- **Film:** [`well_wave.mp4`](well_wave/well_wave.mp4) (12 s). Made by `build_scene.py` from `echo_well/echo_well.npz`.
- **Computed.** The glow on the wall is the same time-domain solution as in `echo_well/`, laid on the three-dimensional well: the pulse, its ringing at the barrier, the copies returned by the films, and the echo. The trace below is the distant observer's record.
- **Scale and symbols** as in `well_anatomy/`. The well lies on its side, floor at the left, so that it reads like the flat film.

### How a deposit on the floor looks from each film above it

![spread](spread/spread_poster.png)

- **Film:** [`spread.mp4`](spread/spread.mp4) (10 s). Made by `build_scene.py`.
- **Computed.** The image of a falling charge on a film at height h, when the charge has reached height z: σ(ρ) = X / (2π(X² + ρ²)^(3/2)), X = (h²/z + z)/2 (`notebooks/revision-analysis/MICROSCOPIC_SPECTRUM_AND_OPEN_ITEMS.md` §6). Each cell shows the mean of σ over it. The readout gives the image's radius in the film's own cells and how much its peak has fallen since the charge passed.
- **To scale within the picture.** One patch of horizon 64 Planck lengths wide on the seven lowest layers: the floor's cells are 1 Planck length across and each film's cells are as wide as the film is high, so each layer has a quarter of the cells of the one below.
- **Not to scale.** The layers are drawn equally spaced; their heights double. The fading from layer to layer is compressed (logarithmic).
- **What it shows.** Once the charge rests on the floor, each film up sees it twice as wide in its own cells and about a quarter as sharp: the films lose two bits of its position at each step.

### Two black holes become one

![merger](merger/merger_poster.png)

- **Film and stills:** [`merger.mp4`](merger/merger.mp4) (14 s); `merger_poster.png` (18 ms before the peak of the wave), `merger_remnant.png` (14 ms after). Made by `prepare.py` then `build_scene.py`.
- **From the simulation** (SXS:BBH:0389, equal masses, no spin, scaled so the remnant has 62.7 solar masses): the horizons' positions and areal radii, the moment the common horizon forms (2.5 ms before the peak of the wave), the (2,2) strain, and the count of bits on the horizons, which is their area over 4 Planck areas ln 2: 3.285×10⁸⁰ before, 5.138×10⁸⁰ after, 1.853×10⁸⁰ written.
- **From IHD.** The number of films: 28 on each hole, 30 on the remnant, with ħ at the top of the band (Revision 16.1).
- **Drawn, not simulated.** The horizons are spheres of their areal radius; their true shapes are not in the public data. The surface is the strain in the orbital plane, enlarged; it falls as 1/distance. The stripes on the final hole only show its turning. Time runs slower in the film near the merger.

### The echo against the data

![echo against the data](echo_data/echo_data_poster.png)

- **Film:** [`echo_data.mp4`](echo_data/echo_data.mp4) (35 s). Made by `prepare.py` then `render.py`.
- **Data.** The public strain of GW250114 already stored for the third echo search, put through that search's own code (`notebooks/revision-analysis/ringdown/echo_search_v3.py`) unchanged. `prepare.py` reproduces the stored numbers before it keeps anything: fitted signal-to-noise 45.7 and 47.7, value at the predicted time 0.96, expected value of the prediction 3.79.
- **Top:** the Livingston record divided by its noise, drawn between 60 and 500 Hz; the merger with the fitted simulated waveform; the echo the cells law predicts, to the same scale. It is smaller than the noise in every sample.
- **Bottom:** what the search computes, for each time the echo could begin, and on the right the same measure at 12,449 places in the noise.
- **The three cases shown.** The record as it is: 0.96 at the predicted time, lower than 99% of the noise. With the predicted echo added to the record: 4.37, which noise reaches 2 times in 1000. With 0.68 of it, the limit for this event alone (typical noise): 3.17.
- **Assumption.** The echo's size takes the wave entering the horizon from the strain peak. From the horizon's formation the prediction is a third larger (5.13) and the limit is 0.48. See `notebooks/revision-analysis/ECHO_SEARCH_V3.md` for all seven events.
- **One thing the wider stretch shows.** The search's rule covers only the 10.8 ms either side of the predicted time. The film draws 44 to 894 ms after the peak, part of which had not been drawn before. Its largest value is 4.23, at 103 ms, in both detectors (3.44 and 3.05) and unchanged when the fitted merger is taken out. Noise alone gives as much in one stretch of this length in 19. No version of the stack puts an echo there. Looked at after the fact; it has no standing as a result. *Author, 2026-10-12: noted and not followed up.*

### What a camera would see, and the light the films would return

![shadow](kerr_shadow/kerr_shadow.png)
![returned light](kerr_shadow/kerr_shadow_returned.png)

- **Film and stills:** [`kerr_shadow.mp4`](kerr_shadow/kerr_shadow.mp4) (24 s), `kerr_shadow.png`, `kerr_shadow_returned.png`. Made by `trace.py` then `render.py`.
- **Computed.** 8.3 million light rays (four to a pixel) traced back from a camera through the geometry of the spinning remnant (spin 0.68; camera 30 GM/c² away, 70° from the spin axis). Each pixel shows the point of the sky its ray came from. The camera circles the axis; because neither the hole nor the sky changes, one traced map serves every frame.
- **Checked three ways.** Without spin, against exact integrals (to 0.02°). The edge of the shadow against its closed form from the orbits of trapped light, the same orbits as in `kerr_remnant/` (within the sampling step, 0.025% of the radius). Fourteen rays against an independent integration in Wolfram Engine with the full metric (`check.wls`, `compare_wolfram.py`): they agree to 6×10⁻⁶ degrees.
- **Painted.** The sky is a grid of 15° squares in four hues, a gold equator and a few stars, one of which passes behind the hole and is drawn into a ring. Brightness and colour are not shifted.
- **First half: general relativity.** The shadow is black.
- **Second half: the model's addition.** The films return part of the light that falls in (`notebooks/revision-analysis/LIGHT_AND_SOURCES.md`). Each film is a uniform sheet at a fixed height, turning with the horizon, so a returned ray keeps its energy and its angular momentum and has its motion across the sheet reversed. The whole sky then appears, faint, inside the shadow. Shown for the halving law with y₀ = 0.3, which returns 2%: first at its true strength, then brightened 30 times. Each film further down adds a fainter copy turned 74° further round the spin axis.
- **What this showed.** The returned light does not go back the way it came, as an earlier note had it. See the correction in `notebooks/revision-analysis/RETURNED_LIGHT_CYGX1.md`.
- **Not included.** The delay of the returned light (231 ms for this remnant), which does not matter for a sky that does not change.

### Evaporation in levels

![evaporation](evaporation/evaporation_poster.png)

- **Film:** [`evaporation.mp4`](evaporation/evaporation.mp4) (35 s). Made by `build_scene.py` with the numbers of `levels.py`.
- **The picture.** The well as a ladder: one ring for each bit of depth, the floor at the left. Counted up from the floor the ladder is the same on every black hole (the floor at 2.3×10³¹ K, each ring half as hot as the one below); holes differ in how many rings there are.
- **Three acts**, from `notebooks/revision-analysis/EVAPORATION_LOG_SPACE.md` §2 to §5, for a hole without spin of 62.7 solar masses:
  1. The sky cools. Each halving of its temperature takes one film out of the band, from the top. None is left after 28.7 halvings, 348 billion years from now; from then on there are no echoes. After 31.4 halvings (380 billion years) the sky is colder than the hole.
  2. The hole shrinks. Each halving of the mass removes one level, erases three quarters of the bits and divides the time left by 8. Landmarks: as hot as today's sky at 0.6 of the Moon's mass; the age of the universe left at 2×10¹¹ kg; one second left at 280 tonnes.
  3. No depth left at a quarter of the Planck mass (5.4 micrograms), where the hole is as hot as its own floor and holds 1.1 bits. The model says nothing beyond.
- **To scale:** the counts of levels and films, and every number shown. `levels.py` reproduces the note's values (lifetime 2.9×10⁷² years, end state M_Planck/4).
- **Not to scale.** The ladder is drawn in bits, so the hole's size, which halves at every level, is not shown. Time runs by levels, not by the clock.
- **Assumption.** Photons and gravitons only. A real hole emits more kinds of particle once it is hot, and ends sooner. Times for the sky assume the expansion continues as with a cosmological constant. The film count uses ħ at the top of the band (Revision 16.1), so the note's 335 billion years becomes 348.

### The energy floor through cosmic history

![floor history](floor_history/floor_history_poster.png)

- **Film:** [`floor_history.mp4`](floor_history/floor_history.mp4) (31 s). Made by `render.py` with `history.py`.
- **Computed.** The corpus's background with the registry's values (matter 0.308, the floor 5.479×10⁻¹⁰ J/m³, H₀ = 67.81; `notebooks/revision-analysis/cosmology/normalisation.py`): the energy densities of the photon bath, of matter and of the floor, and the width of the accessible band, artanh Δ, in bits.
- **Landmarks,** which `history.py` reproduces from the corpus: the floor overtakes the photon bath at redshift 9.70 and matter at 0.31; the accessible band is exactly one bit wide at 0.2218, where the floor's quantum is 3/2 of the expansion's (the one-bit crossing of Revision 16.1 §5); 1.10 bits today; 1.28 in the far future.
- **At the crossing** the film stops and shows the closure registered there (Revision 16.1 eq. 12): expansion rate = K × width of the band × the rate the photon bath alone would give. Then the reading of §13: each of the band's 72.8 e-folds adds the same 3.3×10⁻³⁵ eV to the floor's quantum, 2.43×10⁻³³ eV in all.
- **Status of what is shown.** The closure is registered, not derived. K = 1.396 ± 0.007 comes from DESI and Planck; the registry's own background gives 1.405. Direct addition over the e-folds is a postulate (D16.1-9). The size of the step is the open item.
- **The band on the right** runs from a photon of the bath to the Planck energy: 105.1 doublings at the crossing, one more for each halving of the bath's temperature.

### The well with the remnant's spin

![well with spin](well_spin/well_spin_poster.png)

- **Film:** [`well_spin.mp4`](well_spin/well_spin.mp4) (13 s). Made by `solve.py` then `build_scene.py`.
- **Why.** `echo_well/` and `well_wave/` are for a hole without spin. This is the same experiment on the remnant itself: spin 0.68, 30 films, the wave with two lobes that turns with the hole (l = m = 2).
- **Computed.** A spinning hole has no wave equation in one dimension with a fixed potential, so the field is built from 401 frequencies. At each one Teukolsky's radial equation is solved with the repository's own solver (`notebooks/revision-analysis/ringdown/kerr_response.py`) and the film stack is put in as the condition at the inner end. Drawn is the Sasaki–Nakamura function, which is a plain wave at both ends.
- **Checked.** Without spin the function obeys the Regge–Wheeler equation and conserves flux to 10⁻⁶. With spin 0.68 the barrier's reflection matches the stored kernel to 10⁻⁵ at all 401 frequencies, and at the four frequencies checked the energy crossing the barrier matches it to five digits, including one below twice the horizon's rate, where more comes back than went in. General relativity alone leaves 5×10⁻⁶ at the observer after the first signal.
- **What it shows.** The pulse reaches the barrier, part is turned back, the rest falls 105 bits to the first film; the films return copies; the echo leaves 231 ms after the first signal, 37% of its height with y₀ = 0.5.
- **Painted** in the frame that turns with the horizon, which is the films' own frame. The two colours are the wave's two signs. A wave going down and a wave coming up wind opposite ways round the tube.
- **Not to scale,** as in `well_wave/`: depth in bits, the first 100 drawn short. The mouth has the shape it has without spin; its rings carry the spinning hole's own radial coordinate. For a spinning hole the function's outgoing and ingoing parts far away weigh energy differently, by up to 20%.

### One reel

- **Film:** [`ihd_reel.mp4`](reel/ihd_reel.mp4) (3 minutes 24 seconds, 36 MB). Made by `make_reel.py`, which draws the title cards and joins the films.
- **Order:** the merger, the remnant, what a camera would see, the well with spin, how a deposit spreads, the echo against the data, evaporation in levels, the energy floor. Each film is unchanged and follows a card with its title and one line.
- **Left out on purpose:** `echo_well/` and `well_wave/`, which show on a hole without spin what `well_spin/` shows on the remnant itself, and `well_anatomy/`, which is a still. The order is the list `REEL` at the top of the script.

## Making them again

Films are 1920 by 1080 at 30 frames a second. The scripts beside each film use Python, Blender and ffmpeg. They find their own folders, so no path has to be set; `ffmpeg` must be on your PATH. Large intermediate arrays (`.npz`) and Blender scene files are not included: run the preparing script first, where the entry names one.

```bash
cd animations/kerr_remnant
python orbits.py                              # writes orbits.npz
blender -b -P build_scene.py -- still         # the still; "anim" writes the frames of the film
```

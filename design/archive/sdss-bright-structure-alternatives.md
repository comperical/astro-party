# Screened bright-structure predictors

- A wide cubic predictor at the original detector spacing saved
  35,680 estimated bytes on the held-out exposures. Most of the gain
  came from adding a prediction at the former anchor pixels. The two
  changes together saved 124,021 bytes.
- Linear interpolation predicted the coarse anchor lattice more
  cheaply than cubic in isolation. The full cubic pyramid gave a
  shorter code than coarse-only linear interpolation by 26,579 bytes
  in the same matched screen.
- A half-weight blend with the original neural prediction saved less
  than the direct gated cubic alternative at fine scale. The local
  brightness gate leaves the previous predictor in the faint sky.
- Picking the best interpolation separately for each held-out frame
  improved on the combined cubic variant by only 1,427 additional
  bytes. The codec uses a shared stencil and retains the previous
  body when the new body fails to reduce its actual length.
- Adding an 8 × 8 anchor lattice within the first pass saved a
  further 10,603 estimated bytes on the 59 held-out images. This
  screen used the existing two-scale bodies and the same predictor
  and probability cost. The measured gains are in
  `pyramid-study/deeper-anchors.json`.

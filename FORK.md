# ReShiki dependency

This branch follows [COSMolKit v0.6.6](https://github.com/cosmol-studio/COSMolKit/tree/71826c5f9bb1b335c1e652fd0d44610bf1570683).
Two default features preserve upstream behavior for ordinary users.

## Drawing

The `render` feature on `cosmolkit-depict` includes SVG and PNG drawing and their tests.

ReShiki sets `default-features = false` on its direct dependency on
`cosmolkit-depict`. It uses the detached coordinate API and draws with its
own renderer. This avoids a second SVG and font stack. The CoordGen source,
parameters, embedded templates and chemistry algorithms are unchanged.

To check the two builds, run both commands from this checkout.

```sh
cargo test --locked -p cosmolkit-depict --no-default-features
cargo test --locked -p cosmolkit-depict
```

## InChI clocks

The `browser-clock` feature on `cosmolkit-inchi` retains the upstream
JavaScript elapsed-time clock on Wasm. ReShiki enables it for its browser
app and web packages. An unprocessed Wasm module running without JavaScript
can disable the feature. In that configuration the clock reports unavailable,
which InChI already maps to zero. The embedding host must enforce any
elapsed-time limit. Native builds always use the upstream process CPU clock.

ReShiki checks imports in a plain Wasm host that rejects every JavaScript
call. The browser and plain host are built in separate Cargo invocations so
their feature sets stay independent.

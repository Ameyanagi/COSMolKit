# ReShiki dependency

This branch follows [COSMolKit v0.6.6](https://github.com/cosmol-studio/COSMolKit/tree/71826c5f9bb1b335c1e652fd0d44610bf1570683).
Two default features preserve upstream behavior for ordinary users.

## Drawing

The `render` feature on `cosmolkit-depict` includes SVG and PNG drawing and their tests.

ReShiki sets `default-features = false` on its direct dependency on
`cosmolkit-depict`. It uses the detached coordinate API and draws with its
own renderer. This avoids a second SVG and font stack.

ReShiki also opts into `coordgen-stop-at-zero`. The macrocycle scorer
subtracts penalties from zero. Once a valid shape scores zero, later shapes
cannot beat it. In the upstream loop, a zero score returns before the
candidate counter advances. A long, unsubstituted carbon ring can therefore
keep generating equivalent shapes well past the usual search budget. This
feature accepts the first perfect fit immediately. The default search,
scoring rules, embedded templates and coordinate parameters stay unchanged.

Run these commands from this checkout to check the drawing builds.

```sh
cargo test --locked -p cosmolkit-depict --no-default-features
cargo test --locked -p cosmolkit-depict --no-default-features --features coordgen-stop-at-zero --lib coordgen::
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

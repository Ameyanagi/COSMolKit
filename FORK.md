# ReShiki dependency

This branch follows [COSMolKit v0.6.6](https://github.com/cosmol-studio/COSMolKit/tree/71826c5f9bb1b335c1e652fd0d44610bf1570683).
It adds one Cargo feature, `render`, enabled by default on `cosmolkit-depict`.
The default build retains SVG and PNG drawing and their tests.

ReShiki sets `default-features = false` on its direct dependency on
`cosmolkit-depict`. It uses the detached coordinate API and draws with its
own renderer. This avoids a second SVG and font stack. The CoordGen source,
parameters, embedded templates and chemistry algorithms are unchanged.

To check the two builds, run both commands from this checkout.

```sh
cargo test --locked -p cosmolkit-depict --no-default-features
cargo test --locked -p cosmolkit-depict
```

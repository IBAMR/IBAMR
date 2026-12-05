# PCM volume-expansion test

This is a separate 2D test case for the enthalpy formulation. It starts with
solid aluminum below the melting temperature and heats the PCM with a
volumetric source. The source is multiplied by the PCM VOF, so gas cells are
not heated and interfacial cells receive a volume-weighted source.

The case registers `PhaseChangeDivUSourceFunction` and intentionally does not
register normal or Marangoni surface-tension forcing. This isolates the
velocity divergence associated with the solid-to-liquid density change caused by
a heating source. The `x`-direction is periodic to avoid artificial sidewall constraints; the
bottom and top `y`-boundaries remain physical.

The source is configured in `input2d`:

```text
QPCM {
    function = "10.0e9*exp(-((x1-2.5e-3)/1.0e-3)^2)"
}
```

`QPCM` is a `muParserCartGridFunction`, so its expression can be changed
without recompiling. The expression is in W/m^3 of PCM and may depend on
`x0`, `x1`, and `t`.

The Aluminum values are based on `examples/phase_change/ex4`:

```text
rho_solid   = 2700 kg/m^3
rho_liquid  = 2100 kg/m^3
latent_heat = 3.8384e5 J/kg
T_melt      = 933.6 K
```

For complete melting, the expected volume increase from the configured
densities is approximately 28.57 percent.


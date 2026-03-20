# TinyTapeout Design Review: EKF Module (`ekf.v`)

## TinyTapeout Platform Overview

[TinyTapeout](https://tinytapeout.com/) is a shared silicon manufacturing platform that makes custom chip design accessible and affordable. Designs are placed on shared shuttle runs (currently IHP and SKY130 process nodes).

### Key Specs

| Spec | Value | Source |
|---|---|---|
| Input pins | 8 (`ui_in[7:0]`) | [GPIO Specs](https://tinytapeout.com/specs/gpio/) |
| Output pins | 8 (`uo_out[7:0]`) | [GPIO Specs](https://tinytapeout.com/specs/gpio/) |
| Bidirectional pins | 8 (`uio[7:0]`) | [GPIO Specs](https://tinytapeout.com/specs/gpio/) |
| Clock | `clk` (max ~66 MHz) | [Clock Specs](https://tinytapeout.com/specs/clock/) |
| Reset | `rst_n` (active low) | [GPIO Specs](https://tinytapeout.com/specs/gpio/) |
| Total I/O | 26 pins | [GPIO Specs](https://tinytapeout.com/specs/gpio/) |
| DFFs per tile | ~320 (~40 bytes) | [Memory Specs](https://tinytapeout.com/specs/memory/) |
| Latch bits per tile | ~512 | [Memory Specs](https://tinytapeout.com/specs/memory/) |
| DFF RAM macro | 128 bytes (32x32) in 3x2 tiles | [Memory Specs](https://tinytapeout.com/specs/memory/) |
| External SPI RAM | 64 KB via RP2040 emulation | [Memory Specs](https://tinytapeout.com/specs/memory/) |
| Max output frequency | 33 MHz | [GPIO Specs](https://tinytapeout.com/specs/gpio/) |
| Drive strength | 4 mA | [GPIO Specs](https://tinytapeout.com/specs/gpio/) |
| Supply voltage | 1.71V - 5.5V (demo board 3.3V) | [GPIO Specs](https://tinytapeout.com/specs/gpio/) |

> Full technical specs: [tinytapeout.com/specs](https://tinytapeout.com/specs/)

---

## Current Design Summary

The `ekf.v` module implements a 2-state Extended Kalman Filter (EKF) for orientation estimation, fusing gyroscope and accelerometer data. It uses Q16.16 fixed-point arithmetic throughout.

- **States:** `angle_deg`, `gyro_bias_dps`
- **Inputs:** 16-bit signed `ax_raw`, `ay_raw`, `gz_raw`, 8-bit `dt_ms`
- **Output:** 32-bit signed `angle_out`
- **Features:** Newton-method sqrt, quarter-wave sine LUT with interpolation, atan2 approximation, centrifugal omega estimation, innovation gating

---

## Design Issues for TinyTapeout

### 1. I/O Pin Count Mismatch (Critical)

**TinyTapeout constraint:** Only 8 in + 8 out + 8 bidirectional = 24 data pins ([GPIO Specs](https://tinytapeout.com/specs/gpio/))

**Problem:** The module requires 56 input bits (`16+16+16+8`) and 33 output bits (`32+1`). This exceeds the available pin count by more than 2x.

**Fix:** Add a serial interface (SPI or shift register) to stream data in/out over multiple clock cycles.

### 2. Register Count Exceeds Tile Capacity (Critical)

**TinyTapeout constraint:** ~320 DFFs per tile, ~512 bits with latches ([Memory Specs](https://tinytapeout.com/specs/memory/))

**Problem:** The design uses ~14 state registers at 32 bits each (448 DFFs for state alone), plus working registers in the compute block. The full design likely requires 10+ tiles.

**Fix:** Reduce fixed-point precision from Q16.16 (32-bit) to Q8.8 (16-bit), or aggressively prune state variables. Budget tile count against cost.

### 3. Sine LUT Area (Critical)

**TinyTapeout constraint:** ~512 bits of latch storage per tile ([Memory Specs](https://tinytapeout.com/specs/memory/))

**Problem:** `sin_tbl[0:90]` stores 91 entries of 32 bits = 2,912 bits of ROM. This alone consumes ~6 tiles worth of storage.

**Fix:** Replace with a CORDIC algorithm (no LUT needed), or shrink to a much smaller table (e.g., 16 entries) with higher-order interpolation.

### 4. Division Operator Not Synthesizable (Critical)

**TinyTapeout constraint:** Designs must synthesize on SKY130/IHP standard-cell libraries — no hardware divider primitives ([Specs](https://tinytapeout.com/specs/))

**Problem:** `fp_div` (line 157) uses Verilog's native `/` operator. This is not synthesizable in standard-cell ASIC flows for non-power-of-2 divisors.

**Fix:** Replace with an iterative divider (non-restoring or Newton-Raphson reciprocal). This adds latency but is area-efficient.

### 5. Modulo Operator Not Synthesizable (Critical)

**TinyTapeout constraint:** Same as above — no hardware divider in standard cells ([Specs](https://tinytapeout.com/specs/))

**Problem:** `wrap360` (line 281) uses `a_w % FP_INT_360`. The `%` operator on a non-power-of-2 constant requires a hardware divider.

**Fix:** Replace with iterative subtraction/addition loops, or ensure the fast-path conditional checks (lines 278-279) always catch the value before reaching the modulo.

### 6. Single-Cycle Combinational Explosion (Critical)

**TinyTapeout constraint:** Max clock ~66 MHz with ~10 ns insertion delay on clock path ([Clock Specs](https://tinytapeout.com/specs/clock/))

**Problem:** The `S_COMPUTE` state performs the entire EKF predict + update in one clock cycle: dozens of 32x32 multiplications, divisions, sqrt, atan2, sin/cos lookups all in a single combinational path. The combinational delay would far exceed the ~15 ns cycle time at 66 MHz, and likely even fail at much lower frequencies.

**Fix:** Pipeline the computation across 20-30+ FSM states. Each state performs one or two arithmetic operations, storing intermediate results in registers.

### 7. Expensive 32x32 Multipliers (Major)

**TinyTapeout constraint:** Limited area per tile (~320 DFFs); each 32x32 multiplier uses thousands of gates ([Memory Specs](https://tinytapeout.com/specs/memory/))

**Problem:** `fp_mul` performs `$signed(a) * $signed(b)` producing 64-bit intermediates. The design instantiates dozens of these in a single combinational path, each consuming significant tile area.

**Fix:** Reduce precision to Q8.8 (16-bit), making multiplies 16x16. Alternatively, use a single shared multiplier resource and sequence operations through it.

### 8. `initial` Block for ROM (Minor)

**TinyTapeout constraint:** Designs go through OpenLane ASIC synthesis flow ([Specs](https://tinytapeout.com/specs/))

**Problem:** The `initial begin` block (line 90) initializing `sin_tbl` may not synthesize correctly in ASIC flows. `initial` blocks are simulation constructs.

**Fix:** Implement the LUT as a combinational `case` statement or use a ROM macro provided by the target PDK. (Moot if the LUT is replaced with CORDIC.)

---

## Recommended Adaptation Strategy

| Priority | Action | Impact |
|---|---|---|
| 1 | Add SPI/shift-register I/O wrapper | Enables pin-compatible TinyTapeout interface |
| 2 | Pipeline `S_COMPUTE` into many FSM states | Meets timing, reduces combinational depth |
| 3 | Reduce precision to Q8.8 (16-bit) | Halves register count and multiplier area |
| 4 | Replace `/` and `%` with iterative implementations | Makes design synthesizable |
| 5 | Replace sine LUT with CORDIC | Eliminates 2,912-bit ROM |
| 6 | Estimate post-synthesis tile count | Determines feasibility and cost |

---

## Resource Estimate (Rough)

| Resource | Current | Target (1-2 tiles) |
|---|---|---|
| State registers | ~448+ DFFs (32-bit) | ~112 DFFs (16-bit, pruned) |
| Sine LUT | 2,912 bits | 0 (CORDIC) |
| Multipliers | Dozens of 32x32 | 1 shared 16x16 |
| Dividers | Verilog `/` (not real) | 1 iterative |
| FSM states | 3 | ~30+ |
| I/O bits | 56 in / 33 out | 8+8+8 (serialized) |

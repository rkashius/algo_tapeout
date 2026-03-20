/*
 * project.v — TinyTapeout I/O wrapper for EKF
 * Copyright (c) 2025 Ashwin Rajendra Kumar
 * SPDX-License-Identifier: Apache-2.0
 *
 * Serial byte-loading interface for the EKF module.
 *
 * === PIN MAP ===
 *
 *   ui_in[7:0]   — 8-bit data bus for loading sensor bytes
 *                   Also: ui_in[1:0] = out_sel when reading result
 *
 *   uio_in[2:0]  — byte_addr: selects which byte register to write
 *                     0 = ax_raw[15:8]  (high byte)
 *                     1 = ax_raw[7:0]   (low byte)
 *                     2 = ay_raw[15:8]
 *                     3 = ay_raw[7:0]
 *                     4 = gz_raw[15:8]
 *                     5 = gz_raw[7:0]
 *                     6 = dt_ms[7:0]
 *   uio_in[3]    — load: pulse high for one cycle to latch ui_in
 *   uio_in[4]    — go: pulse high for one cycle to start EKF
 *   uio_in[5]    — unused (input)
 *
 *   uo_out[7:0]  — selected byte of 32-bit angle result
 *                   byte selected by ui_in[1:0]:
 *                     0 = angle_out[31:24]
 *                     1 = angle_out[23:16]
 *                     2 = angle_out[15:8]
 *                     3 = angle_out[7:0]
 *
 *   uio_out[6]   — done flag (pulses high for one cycle when result ready)
 *   uio_out[7]   — busy flag (high while EKF is processing)
 *
 * === USAGE ===
 *
 *   1. Load sensor data: for each byte (addr 0-6),
 *      set ui_in = data, uio_in[2:0] = addr, uio_in[3] = 1, wait 1 clk
 *   2. Start: set uio_in[4] = 1, wait 1 clk
 *   3. Poll: wait until uio[7] (busy) goes low, or uio[6] (done) pulses
 *   4. Read result: set ui_in[1:0] = 0..3 (byte select), read uo_out
 */

`default_nettype none

module tt_um_rkashius_algo_tapeout (
    input  wire [7:0] ui_in,
    output wire [7:0] uo_out,
    input  wire [7:0] uio_in,
    output wire [7:0] uio_out,
    output wire [7:0] uio_oe,
    input  wire       ena,
    input  wire       clk,
    input  wire       rst_n
);

    // --- Control signal extraction ---
    wire [2:0] byte_addr = uio_in[2:0];
    wire       load      = uio_in[3];
    wire       go        = uio_in[4];
    wire [1:0] out_sel   = ui_in[1:0];  // reuse data bus for output byte select

    // --- Input byte registers ---
    reg [7:0] in_bytes [0:6];

    always @(posedge clk or negedge rst_n) begin
        if (!rst_n) begin
            in_bytes[0] <= 0;
            in_bytes[1] <= 0;
            in_bytes[2] <= 0;
            in_bytes[3] <= 0;
            in_bytes[4] <= 0;
            in_bytes[5] <= 0;
            in_bytes[6] <= 0;
        end else if (load && byte_addr <= 3'd6) begin
            in_bytes[byte_addr] <= ui_in;
        end
    end

    // --- Assemble wide inputs from byte registers ---
    wire signed [15:0] ax_raw = {in_bytes[0], in_bytes[1]};
    wire signed [15:0] ay_raw = {in_bytes[2], in_bytes[3]};
    wire signed [15:0] gz_raw = {in_bytes[4], in_bytes[5]};
    wire        [7:0]  dt_ms  = in_bytes[6];

    // --- EKF start pulse (edge detect on 'go') ---
    reg go_prev;
    wire ekf_start = go && !go_prev;

    always @(posedge clk or negedge rst_n) begin
        if (!rst_n)
            go_prev <= 0;
        else
            go_prev <= go;
    end

    // --- EKF instance ---
    wire signed [31:0] angle_out;
    wire               ekf_done;
    wire               ekf_busy;

    ekf u_ekf (
        .clk       (clk),
        .rst_n     (rst_n),
        .start     (ekf_start),
        .ax_raw    (ax_raw),
        .ay_raw    (ay_raw),
        .gz_raw    (gz_raw),
        .dt_ms     (dt_ms),
        .angle_out (angle_out),
        .done      (ekf_done),
        .busy      (ekf_busy)
    );

    // --- Capture result when done ---
    reg [31:0] result_reg;

    always @(posedge clk or negedge rst_n) begin
        if (!rst_n)
            result_reg <= 0;
        else if (ekf_done)
            result_reg <= angle_out;
    end

    // --- Output mux: select byte of result ---
    reg [7:0] out_byte;
    always @(*) begin
        case (out_sel)
            2'd0: out_byte = result_reg[31:24];
            2'd1: out_byte = result_reg[23:16];
            2'd2: out_byte = result_reg[15:8];
            2'd3: out_byte = result_reg[7:0];
        endcase
    end

    assign uo_out = out_byte;

    // --- Bidirectional pins ---
    // uio[5:0] = inputs (byte_addr, load, go, unused)
    // uio[7:6] = outputs (busy, done)
    assign uio_oe  = 8'b1100_0000;
    assign uio_out = {ekf_busy, ekf_done, 6'b0};

    // --- Suppress unused signals ---
    wire _unused = &{ena, uio_in[5], 1'b0};

endmodule

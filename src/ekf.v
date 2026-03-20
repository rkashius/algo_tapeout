/*
 * ekf.v — Fixed-point EKF for ASIC (TinyTapeout / Skywater 130nm)
 *
 * Fully synthesizable, division-free, single-file design.
 * All division replaced with multiply-only alternatives:
 *   - sqrt via inverse-sqrt Newton iterations (multiply + shift)
 *   - atan2 division via Newton-Raphson reciprocal
 *   - Kalman 1/det_S via Newton-Raphson reciprocal
 *   - RADIUS_M division via left shift (1/16 = <<4)
 *   - dt/1000 via multiply by reciprocal constant
 *   - wrap360 modulo via repeated add/sub
 *
 * 2-state EKF [angle_deg, gyro_bias_dps] fusing gyro integration and 2D
 * accelerometer measurements with centrifugal omega estimation.
 *
 * Q16.16 fixed-point (signed 32-bit). No `/` or `%` operators.
 *
 * Interface:
 *   Assert `start` for one cycle with sensor data.
 *   `done` pulses high when `angle_out` is valid.
 *   `busy` is high while processing (3 cycles: COMPUTE1, COMPUTE2, DONE).
 */

`default_nettype none

module ekf (
    input  wire        clk,
    input  wire        rst_n,
    input  wire        start,
    input  wire signed [15:0] ax_raw,
    input  wire signed [15:0] ay_raw,
    input  wire signed [15:0] gz_raw,
    input  wire        [7:0]  dt_ms,
    output reg  signed [31:0] angle_out,
    output reg                done,
    output wire               busy
);

    /* ================================================================
     * Q16.16 fixed-point constants
     * ================================================================ */

    localparam FP_SHIFT = 16;
    localparam signed [31:0] FP_ONE  = 32'sh0001_0000;
    localparam signed [31:0] FP_HALF = 32'sh0000_8000;
    localparam signed [31:0] FP_NAN  = 32'sh8000_0000;
    localparam signed [15:0] GYRO_NAN = 16'sh8000;

    localparam signed [31:0] RADIUS_M     = 32'sh0000_1000;  // 0.0625
    localparam signed [31:0] G_MPS2       = 32'sh0009_CF5C;  // 9.81
    localparam signed [31:0] GYRO_SAT_DPS = 32'sh079E_0000;  // 1950.0
    localparam signed [31:0] ACCEL_SAT_G  = 32'sh000F_8000;  // 15.5
    localparam signed [31:0] NORM_TOL     = 32'sh0000_599A;  // 0.35
    localparam signed [31:0] INNOV_GATE_SQ= FP_ONE;          // 1.0
    localparam signed [31:0] GRAV_CLAMP_LO= FP_HALF;         // 0.5
    localparam signed [31:0] GRAV_CLAMP_HI= 32'sh0001_8000;  // 1.5
    localparam signed [31:0] DEG2RAD_K    = 32'sh0000_0478;   // 0.0174533
    localparam signed [31:0] RAD2DEG_K    = 32'sh0039_4BB8;   // 57.29578
    localparam signed [31:0] CF_SCALE     = 32'sh0000_D99A;   // 0.85

    localparam signed [31:0] Q_ANGLE_BASE = 32'sh0000_199A;   // 0.1
    localparam signed [31:0] Q_BIAS_BASE  = 32'sh0000_0CCD;   // 0.05
    localparam signed [31:0] R_ACCEL      = 32'sh0000_8000;   // 0.5
    localparam signed [31:0] CENTER_ALPHA = 32'sh0000_051F;   // 0.02
    localparam signed [31:0] NORM_REF_ALPHA=32'sh0000_0148;   // 0.005
    localparam signed [31:0] GRAV_UPD_ALPHA=32'sh0000_028F;   // 0.01

    localparam signed [31:0] FP_INT_5    = 32'sh0005_0000;
    localparam signed [31:0] FP_INT_10   = 32'sh000A_0000;
    localparam signed [31:0] FP_INT_30   = 32'sh001E_0000;
    localparam signed [31:0] FP_INT_45   = 32'sh002D_0000;
    localparam signed [31:0] FP_INT_50   = 32'sh0032_0000;
    localparam signed [31:0] FP_INT_90   = 32'sh005A_0000;
    localparam signed [31:0] FP_INT_100  = 32'sh0064_0000;
    localparam signed [31:0] FP_INT_180  = 32'sh00B4_0000;
    localparam signed [31:0] FP_INT_200  = 32'sh00C8_0000;
    localparam signed [31:0] FP_INT_360  = 32'sh0168_0000;
    localparam signed [31:0] FP_INT_1000 = 32'sh03E8_0000;
    localparam signed [31:0] FP_K_15_64  = 32'sh000F_A3D7;   // 15.64
    localparam signed [31:0] FP_K_0_1    = 32'sh0000_199A;   // 0.1

    // 3.0 in Q16.16
    localparam signed [31:0] FP_THREE = 32'sh0003_0000;
    // 2.0 in Q16.16
    localparam signed [31:0] FP_TWO   = 32'sh0002_0000;

    // dt = dt_ms * 66 ≈ dt_ms * 65536/1000 (Q16.16 seconds, <1% error)
    localparam [31:0] INV_1000_Q16 = 32'd66;

    /* ================================================================
     * Quarter-wave sine table (sin(i deg) * 65536, i = 0..90)
     * ================================================================ */

    reg signed [31:0] sin_tbl [0:90];
    initial begin
        sin_tbl[ 0] = 32'd0;     sin_tbl[ 1] = 32'd1144;
        sin_tbl[ 2] = 32'd2287;  sin_tbl[ 3] = 32'd3430;
        sin_tbl[ 4] = 32'd4572;  sin_tbl[ 5] = 32'd5712;
        sin_tbl[ 6] = 32'd6850;  sin_tbl[ 7] = 32'd7987;
        sin_tbl[ 8] = 32'd9121;  sin_tbl[ 9] = 32'd10252;
        sin_tbl[10] = 32'd11380; sin_tbl[11] = 32'd12505;
        sin_tbl[12] = 32'd13626; sin_tbl[13] = 32'd14742;
        sin_tbl[14] = 32'd15855; sin_tbl[15] = 32'd16962;
        sin_tbl[16] = 32'd18064; sin_tbl[17] = 32'd19161;
        sin_tbl[18] = 32'd20252; sin_tbl[19] = 32'd21336;
        sin_tbl[20] = 32'd22415; sin_tbl[21] = 32'd23486;
        sin_tbl[22] = 32'd24550; sin_tbl[23] = 32'd25607;
        sin_tbl[24] = 32'd26656; sin_tbl[25] = 32'd27697;
        sin_tbl[26] = 32'd28729; sin_tbl[27] = 32'd29753;
        sin_tbl[28] = 32'd30767; sin_tbl[29] = 32'd31772;
        sin_tbl[30] = 32'd32768; sin_tbl[31] = 32'd33754;
        sin_tbl[32] = 32'd34729; sin_tbl[33] = 32'd35693;
        sin_tbl[34] = 32'd36647; sin_tbl[35] = 32'd37590;
        sin_tbl[36] = 32'd38521; sin_tbl[37] = 32'd39441;
        sin_tbl[38] = 32'd40348; sin_tbl[39] = 32'd41243;
        sin_tbl[40] = 32'd42126; sin_tbl[41] = 32'd42995;
        sin_tbl[42] = 32'd43852; sin_tbl[43] = 32'd44695;
        sin_tbl[44] = 32'd45525; sin_tbl[45] = 32'd46341;
        sin_tbl[46] = 32'd47143; sin_tbl[47] = 32'd47930;
        sin_tbl[48] = 32'd48703; sin_tbl[49] = 32'd49461;
        sin_tbl[50] = 32'd50203; sin_tbl[51] = 32'd50931;
        sin_tbl[52] = 32'd51643; sin_tbl[53] = 32'd52339;
        sin_tbl[54] = 32'd53020; sin_tbl[55] = 32'd53684;
        sin_tbl[56] = 32'd54332; sin_tbl[57] = 32'd54963;
        sin_tbl[58] = 32'd55578; sin_tbl[59] = 32'd56175;
        sin_tbl[60] = 32'd56756; sin_tbl[61] = 32'd57319;
        sin_tbl[62] = 32'd57865; sin_tbl[63] = 32'd58393;
        sin_tbl[64] = 32'd58903; sin_tbl[65] = 32'd59396;
        sin_tbl[66] = 32'd59870; sin_tbl[67] = 32'd60326;
        sin_tbl[68] = 32'd60764; sin_tbl[69] = 32'd61183;
        sin_tbl[70] = 32'd61584; sin_tbl[71] = 32'd61966;
        sin_tbl[72] = 32'd62328; sin_tbl[73] = 32'd62672;
        sin_tbl[74] = 32'd62997; sin_tbl[75] = 32'd63303;
        sin_tbl[76] = 32'd63589; sin_tbl[77] = 32'd63856;
        sin_tbl[78] = 32'd64104; sin_tbl[79] = 32'd64332;
        sin_tbl[80] = 32'd64540; sin_tbl[81] = 32'd64729;
        sin_tbl[82] = 32'd64898; sin_tbl[83] = 32'd65048;
        sin_tbl[84] = 32'd65177; sin_tbl[85] = 32'd65287;
        sin_tbl[86] = 32'd65376; sin_tbl[87] = 32'd65446;
        sin_tbl[88] = 32'd65496; sin_tbl[89] = 32'd65526;
        sin_tbl[90] = 32'd65536;
    end

    /* ================================================================
     * Combinational arithmetic functions — NO division, NO modulo
     * ================================================================ */

    function signed [31:0] fp_mul;
        input signed [31:0] a, b;
        reg signed [63:0] wide;
        begin
            wide = $signed(a) * $signed(b);
            fp_mul = wide[47:16];
        end
    endfunction

    function signed [31:0] fp_abs_fn;
        input signed [31:0] x;
        begin fp_abs_fn = (x < 0) ? -x : x; end
    endfunction

    function signed [31:0] fp_max_fn;
        input signed [31:0] a, b;
        begin fp_max_fn = (a > b) ? a : b; end
    endfunction

    function signed [31:0] fp_min_fn;
        input signed [31:0] a, b;
        begin fp_min_fn = (a < b) ? a : b; end
    endfunction

    function [4:0] clz32;
        input [31:0] x;
        reg [4:0] n;
        begin
            n = 0;
            if (x[31:16] == 16'b0) begin n = n + 16; x = x << 16; end
            if (x[31:24] == 8'b0)  begin n = n + 8;  x = x << 8;  end
            if (x[31:28] == 4'b0)  begin n = n + 4;  x = x << 4;  end
            if (x[31:30] == 2'b0)  begin n = n + 2;  x = x << 2;  end
            if (x[31]    == 1'b0)  begin n = n + 1;               end
            clz32 = n;
        end
    endfunction

    /* ---- Newton-Raphson reciprocal: 1/b in Q16.16 (3 iterations) ----
     * Initial estimate from CLZ, then r = r * (2 - b*r) three times.
     * Input b must be positive and nonzero.
     */
    function signed [31:0] fp_recip;
        input signed [31:0] b;
        reg [31:0] bu;
        reg [5:0] lz;
        reg signed [31:0] r;
        begin
            bu = fp_abs_fn(b);
            if (bu == 0) begin
                fp_recip = 32'sh7FFF_FFFF;
            end else begin
                // Initial estimate: 1/b ≈ 2^(32 - msb(b)) >> 16
                // For Q16.16: if b has MSB at position p, then b ≈ 2^(p-16)
                // so 1/b ≈ 2^(16-p) = 2^(16-p) in Q16.16 = 2^(32-p)
                lz = clz32(bu);
                // r0 = 2^(2*16 - (31-lz)) = 2^(lz+1) as a Q16.16 value
                // Simpler: r0 = (1 << (lz + 1)) which is Q16.16 for 1/b
                r = 32'd1 << (lz + 1);
                // Iteration 1: r = r * (2 - b*r)
                r = fp_mul(r, FP_TWO - fp_mul(bu, r));
                // Iteration 2
                r = fp_mul(r, FP_TWO - fp_mul(bu, r));
                // Iteration 3
                r = fp_mul(r, FP_TWO - fp_mul(bu, r));
                // Apply sign
                fp_recip = (b < 0) ? -r : r;
            end
        end
    endfunction

    /* ---- fp_div via reciprocal: a/b = a * (1/b) ---- */
    function signed [31:0] fp_div;
        input signed [31:0] a, b;
        begin
            fp_div = fp_mul(a, fp_recip(b));
        end
    endfunction

    /* ---- Fixed-point sqrt via inverse-sqrt Newton method ----
     * Computes sqrt(val) = val * (1/sqrt(val))
     * Using: y = y * (3 - val*y^2) / 2, iterated 3 times
     * No division needed — only multiply and shift.
     */
    function signed [31:0] fp_sqrt;
        input signed [31:0] val;
        reg [31:0] u;
        reg [5:0] msb_pos, half;
        reg signed [31:0] y, val_y2;
        begin
            if (val <= 0) begin
                fp_sqrt = 0;
            end else begin
                u = val;
                msb_pos = 6'd31 - clz32(u);
                // Initial estimate for 1/sqrt(val):
                // if val ≈ 2^(msb-16) in Q16.16, then 1/sqrt ≈ 2^(16-(msb-16)/2)
                // = 2^(24 - msb/2). In Q16.16 this is 2^(24 - msb/2).
                half = (msb_pos + 6'd16) >> 1;
                // y0 estimates sqrt(val), we want 1/sqrt(val) ≈ 1/y0
                // Start with y = 2^(32 - half - 1) as rough 1/sqrt estimate in Q16.16
                y = 32'd1 << (6'd31 - half);
                // Newton iteration for inverse sqrt: y = y * (3 - val*y^2) / 2
                val_y2 = fp_mul(u, fp_mul(y, y));
                y = fp_mul(y, (FP_THREE - val_y2)) >>> 1;
                // Iteration 2
                val_y2 = fp_mul(u, fp_mul(y, y));
                y = fp_mul(y, (FP_THREE - val_y2)) >>> 1;
                // Iteration 3
                val_y2 = fp_mul(u, fp_mul(y, y));
                y = fp_mul(y, (FP_THREE - val_y2)) >>> 1;
                // sqrt(val) = val * (1/sqrt(val))
                fp_sqrt = fp_mul(u, y);
            end
        end
    endfunction

    /* ---- sin_lookup: angle folded to [0, 90] Q16.16 ---- */
    function signed [31:0] sin_lookup;
        input signed [31:0] a;
        reg [6:0] idx;
        reg [15:0] fr;
        reg signed [31:0] s0, s1;
        reg signed [63:0] interp;
        begin
            idx = a[22:16];
            fr  = a[15:0];
            if (idx >= 7'd90)
                sin_lookup = 32'd65536;
            else begin
                s0 = sin_tbl[idx];
                s1 = sin_tbl[idx + 1];
                interp = $signed(s1 - s0) * $signed({16'b0, fr});
                sin_lookup = s0 + interp[47:16];
            end
        end
    endfunction

    function signed [31:0] fp_sin_wrap;
        input signed [31:0] a;
        reg neg;
        reg signed [31:0] a_adj;
        begin
            a_adj = a; neg = 0;
            if (a_adj >= FP_INT_180) begin a_adj = a_adj - FP_INT_180; neg = 1; end
            if (a_adj > FP_INT_90)   a_adj = FP_INT_180 - a_adj;
            fp_sin_wrap = neg ? -sin_lookup(a_adj) : sin_lookup(a_adj);
        end
    endfunction

    function signed [31:0] fp_cos_wrap;
        input signed [31:0] a;
        reg signed [31:0] a_s;
        begin
            a_s = a + FP_INT_90;
            if (a_s >= FP_INT_360) a_s = a_s - FP_INT_360;
            fp_cos_wrap = fp_sin_wrap(a_s);
        end
    endfunction

    // wrap to [0, 360) — repeated add/sub, no modulo
    function signed [31:0] wrap360;
        input signed [31:0] a;
        reg signed [31:0] w;
        begin
            w = a;
            if (w >= FP_INT_360) w = w - FP_INT_360;
            if (w >= FP_INT_360) w = w - FP_INT_360;
            if (w < 0) w = w + FP_INT_360;
            if (w < 0) w = w + FP_INT_360;
            if (w >= FP_INT_360) w = 0;
            if (w < 0)           w = 0;
            wrap360 = w;
        end
    endfunction

    /* ---- atan2(y,x) using reciprocal instead of division ---- */
    function signed [31:0] fp_atan2_deg;
        input signed [31:0] y, x;
        reg signed [31:0] ax, ay, num, den, r, omr, angle;
        reg swapped;
        begin
            if (x == 0 && y == 0) begin
                fp_atan2_deg = 0;
            end else begin
                ax = fp_abs_fn(x);
                ay = fp_abs_fn(y);
                swapped = (ay > ax);
                num = swapped ? ax : ay;
                den = swapped ? ay : ax;
                r = fp_mul(num, fp_recip(den));  // num/den via reciprocal
                omr = FP_ONE - r;
                angle = fp_mul(FP_INT_45, r)
                      + fp_mul(fp_mul(FP_K_15_64, r), omr);
                if (swapped) angle = FP_INT_90  - angle;
                if (x < 0)   angle = FP_INT_180 - angle;
                if (y < 0)   angle = -angle;
                fp_atan2_deg = angle;
            end
        end
    endfunction

    /* ---- omega_from_centrifugal (division by RADIUS_M = 1/16 → shift) ---- */
    function signed [31:0] omega_from_centrifugal;
        input signed [31:0] ax, ay;
        reg signed [31:0] mag_sq, cf_g, inner, omega_rad;
        begin
            mag_sq = fp_mul(ax, ax) + fp_mul(ay, ay);
            if (mag_sq <= FP_ONE) begin
                omega_from_centrifugal = 0;
            end else begin
                cf_g      = fp_sqrt(mag_sq - FP_ONE);
                // inner = cf_g * G_MPS2 / RADIUS_M
                // RADIUS_M = 0.0625 = 1/16, so /RADIUS_M = *16 = <<4
                inner     = fp_mul(cf_g, G_MPS2) <<< 4;
                omega_rad = fp_sqrt(inner);
                omega_from_centrifugal = fp_mul(fp_mul(omega_rad, RAD2DEG_K), CF_SCALE);
            end
        end
    endfunction

    /* ================================================================
     * EKF state registers
     * ================================================================ */

    reg signed [31:0] st_angle, st_bias, st_angle_wrap;
    reg signed [31:0] st_P00, st_P01, st_P10, st_P11;
    reg signed [31:0] st_center_x, st_center_y;
    reg                st_center_valid;
    reg signed [31:0] st_gravity_ref, st_gravity_est;
    reg signed [31:0] st_prev_accel_raw;
    reg signed [31:0] st_accel_angle_accum;
    reg signed [31:0] st_last_gyro_sign;

    /* ================================================================
     * FSM — pipelined into 3 stages to reduce combinational depth
     *
     *   S_IDLE     — wait for start
     *   S_COMPUTE1 — convert inputs, norms, atan2, validity, predict
     *   S_COMPUTE2 — Kalman update (needs reciprocal of det_S)
     *   S_DONE     — output result
     * ================================================================ */

    localparam [2:0]
        S_IDLE     = 3'd0,
        S_COMPUTE1 = 3'd1,
        S_COMPUTE2 = 3'd2,
        S_DONE     = 3'd3;

    reg [2:0] state;
    assign busy = (state != S_IDLE);

    // Intermediate registers between COMPUTE1 and COMPUTE2
    reg signed [31:0] w_cx, w_cy, w_cm_sq, w_centered_mag;
    reg signed [31:0] w_delta_v;
    reg signed [31:0] w_p00, w_p01, w_p10, w_p11;
    reg               w_acc_valid;
    reg               w_updated;

    always @(posedge clk or negedge rst_n) begin
        if (!rst_n) begin
            state     <= S_IDLE;
            done      <= 0;
            angle_out <= 0;
            st_angle <= 0; st_bias <= 0; st_angle_wrap <= 0;
            st_P00 <= FP_ONE; st_P01 <= 0; st_P10 <= 0; st_P11 <= FP_ONE;
            st_center_x <= 0; st_center_y <= 0; st_center_valid <= 0;
            st_gravity_ref <= FP_ONE; st_gravity_est <= FP_ONE;
            st_prev_accel_raw <= 0; st_accel_angle_accum <= 0;
            st_last_gyro_sign <= -FP_ONE;
            w_updated <= 0;
        end else begin
            done <= 0;

            case (state)

            S_IDLE: begin
                if (start) state <= S_COMPUTE1;
            end

            /* ============================================================
             * COMPUTE1: input conversion, atan2, validity, predict,
             *           centrifugal, covariance predict
             * ============================================================ */
            S_COMPUTE1: begin : compute1_blk
                reg signed [31:0] ax_g, ay_g, gyro_dps, dt;
                reg signed [31:0] raw_norm;
                reg signed [31:0] cx, cy, cm_sq, centered_mag;
                reg gyro_avail, gyro_sat, gyro_ok, accel_sat, norm_valid, acc_valid;
                reg signed [31:0] rate_dps, Q_angle;
                reg signed [31:0] omega_cf, sign_v;
                reg signed [31:0] raw_v, delta_acc;
                reg signed [31:0] rate_v, delta_v, dt_P11;
                reg signed [31:0] p00, p01, p10, p11;

                // Convert raw inputs to Q16.16
                ax_g = {{11{ax_raw[15]}}, ax_raw, 5'b0};
                ay_g = {{11{ay_raw[15]}}, ay_raw, 5'b0};
                if (gz_raw == GYRO_NAN)
                    gyro_dps = FP_NAN;
                else
                    gyro_dps = $signed(gz_raw) * 32'sd4000;
                dt = {{16{1'b0}}, dt_ms} * INV_1000_Q16;

                raw_norm = fp_sqrt(fp_mul(ax_g, ax_g) + fp_mul(ay_g, ay_g));

                // First sample: initialize
                if (!st_center_valid) begin
                    st_center_x       <= ax_g;
                    st_center_y       <= ay_g;
                    st_gravity_ref    <= raw_norm;
                    st_prev_accel_raw <= fp_atan2_deg(ax_g, ay_g);
                    st_center_valid   <= 1;
                    angle_out         <= st_angle;
                    done              <= 1;
                    state             <= S_IDLE;
                end else begin
                    // Update accel angle accumulator
                    raw_v = fp_atan2_deg(ax_g, ay_g);
                    delta_acc = raw_v - st_prev_accel_raw;
                    if (delta_acc >  FP_INT_180) delta_acc = delta_acc - FP_INT_360;
                    if (delta_acc < -FP_INT_180) delta_acc = delta_acc + FP_INT_360;
                    st_accel_angle_accum <= st_accel_angle_accum + delta_acc;
                    st_prev_accel_raw    <= raw_v;

                    // Sensor validity
                    gyro_avail = (gyro_dps != FP_NAN);
                    gyro_sat   = gyro_avail && (fp_abs_fn(gyro_dps) >= GYRO_SAT_DPS);
                    gyro_ok    = gyro_avail && !gyro_sat;
                    accel_sat  = (fp_abs_fn(ax_g) >= ACCEL_SAT_G) ||
                                 (fp_abs_fn(ay_g) >= ACCEL_SAT_G);
                    norm_valid = (fp_abs_fn(raw_norm - st_gravity_ref)
                                  < fp_mul(NORM_TOL, st_gravity_ref));
                    acc_valid  = norm_valid && !accel_sat;

                    // Update gravity reference
                    if (acc_valid && gyro_ok && fp_abs_fn(gyro_dps) < FP_INT_5)
                        st_gravity_ref <= st_gravity_ref +
                            fp_mul(NORM_REF_ALPHA, raw_norm - st_gravity_ref);

                    // Update center
                    if (acc_valid && gyro_ok) begin
                        st_center_x <= st_center_x +
                            fp_mul(CENTER_ALPHA, ax_g - st_center_x);
                        st_center_y <= st_center_y +
                            fp_mul(CENTER_ALPHA, ay_g - st_center_y);
                    end

                    // Centered accel
                    cx = ax_g - st_center_x;
                    cy = ay_g - st_center_y;
                    cm_sq = fp_mul(cx, cx) + fp_mul(cy, cy);
                    centered_mag = fp_sqrt(cm_sq);

                    // PREDICT: determine rate and Q
                    omega_cf = 0;
                    sign_v = st_last_gyro_sign;
                    if (gyro_ok) begin
                        rate_dps = gyro_dps;
                        Q_angle  = Q_ANGLE_BASE;
                        st_accel_angle_accum <= 0;
                    end else if (gyro_sat) begin
                        if (!accel_sat) begin
                            omega_cf = omega_from_centrifugal(ax_g, ay_g);
                            if (gyro_dps != FP_NAN && fp_abs_fn(gyro_dps) > FP_INT_10) begin
                                sign_v = (gyro_dps > 0) ? FP_ONE : -FP_ONE;
                                st_last_gyro_sign <= sign_v;
                            end else if (fp_abs_fn(st_accel_angle_accum) > FP_INT_30)
                                sign_v = (st_accel_angle_accum < 0) ? -FP_ONE : FP_ONE;
                            rate_dps = fp_mul(fp_max_fn(fp_abs_fn(omega_cf),
                                                        fp_abs_fn(gyro_dps)),
                                              sign_v) + st_bias;
                            Q_angle = fp_mul(Q_ANGLE_BASE, FP_INT_50);
                        end else begin
                            rate_dps = gyro_dps;
                            Q_angle  = fp_mul(Q_ANGLE_BASE, FP_INT_100);
                        end
                    end else begin
                        // No gyro
                        if (!accel_sat) begin
                            omega_cf = omega_from_centrifugal(ax_g, ay_g);
                            if (gyro_dps != FP_NAN && fp_abs_fn(gyro_dps) > FP_INT_10) begin
                                sign_v = (gyro_dps > 0) ? FP_ONE : -FP_ONE;
                                st_last_gyro_sign <= sign_v;
                            end else if (fp_abs_fn(st_accel_angle_accum) > FP_INT_30)
                                sign_v = (st_accel_angle_accum < 0) ? -FP_ONE : FP_ONE;
                            rate_dps = fp_mul(omega_cf, sign_v) + st_bias;
                            Q_angle  = fp_mul(Q_ANGLE_BASE, FP_INT_200);
                        end else begin
                            rate_dps = st_bias;
                            Q_angle  = fp_mul(Q_ANGLE_BASE, FP_INT_1000);
                        end
                    end

                    // Execute predict
                    rate_v  = rate_dps - st_bias;
                    delta_v = fp_mul(rate_v, dt);
                    st_angle      <= st_angle + delta_v;
                    st_angle_wrap <= wrap360(st_angle_wrap + delta_v);

                    // Covariance predict
                    dt_P11 = fp_mul(dt, st_P11);
                    p00 = st_P00 + fp_mul(dt, -st_P10 - st_P01 + dt_P11)
                          + fp_mul(Q_angle, dt);
                    p01 = st_P01 - dt_P11;
                    p10 = st_P10 - dt_P11;
                    p11 = st_P11 + fp_mul(Q_BIAS_BASE, dt);

                    // Save intermediates for COMPUTE2
                    w_cx           <= cx;
                    w_cy           <= cy;
                    w_cm_sq        <= cm_sq;
                    w_centered_mag <= centered_mag;
                    w_delta_v      <= delta_v;
                    w_p00 <= p00; w_p01 <= p01;
                    w_p10 <= p10; w_p11 <= p11;
                    w_acc_valid    <= acc_valid;
                    w_updated      <= 0;

                    state <= S_COMPUTE2;
                end
            end

            /* ============================================================
             * COMPUTE2: Kalman update (if conditions met)
             * Reciprocal of det_S computed here via fp_recip
             * ============================================================ */
            S_COMPUTE2: begin : compute2_blk
                reg signed [31:0] cos_t, sin_t;
                reg signed [31:0] yx, yy;
                reg signed [31:0] H00, H10;
                reg signed [31:0] S00, S11, S01, det_S;
                reg signed [31:0] inv_det;
                reg signed [31:0] Si00, Si11, Si01;
                reg signed [31:0] PHt00, PHt01, PHt10, PHt11;
                reg signed [31:0] K00, K01, K10, K11;
                reg signed [31:0] d_angle, d_bias;
                reg signed [31:0] KH00, KH10;
                reg signed [31:0] new_P00, new_P01, new_P10, new_P11;
                reg signed [31:0] p00, p01, p10, p11;
                reg signed [31:0] new_g;
                reg               updated;

                p00 = w_p00; p01 = w_p01;
                p10 = w_p10; p11 = w_p11;
                updated = 0;

                if (w_acc_valid && w_centered_mag > FP_K_0_1) begin
                    cos_t = fp_cos_wrap(wrap360(st_angle_wrap));
                    sin_t = fp_sin_wrap(wrap360(st_angle_wrap));

                    yx = w_cx - fp_mul(st_gravity_est, cos_t);
                    yy = w_cy - fp_mul(st_gravity_est, sin_t);

                    if (fp_mul(yx, yx) + fp_mul(yy, yy) <= INNOV_GATE_SQ) begin
                        H00 = -fp_mul(fp_mul(st_gravity_est, sin_t), DEG2RAD_K);
                        H10 =  fp_mul(fp_mul(st_gravity_est, cos_t), DEG2RAD_K);

                        S00 = fp_mul(fp_mul(H00, H00), p00) + R_ACCEL;
                        S11 = fp_mul(fp_mul(H10, H10), p00) + R_ACCEL;
                        S01 = fp_mul(fp_mul(H00, H10), p00);
                        det_S = fp_mul(S00, S11) - fp_mul(S01, S01);

                        if (fp_abs_fn(det_S) >= 32'd2) begin
                            // Compute 1/det_S via Newton-Raphson reciprocal
                            inv_det = fp_recip(det_S);
                            Si00 =  fp_mul(S11, inv_det);
                            Si11 =  fp_mul(S00, inv_det);
                            Si01 = -fp_mul(S01, inv_det);

                            PHt00 = fp_mul(p00, H00);
                            PHt01 = fp_mul(p00, H10);
                            PHt10 = fp_mul(p10, H00);
                            PHt11 = fp_mul(p10, H10);

                            K00 = fp_mul(PHt00, Si00) + fp_mul(PHt01, Si01);
                            K01 = fp_mul(PHt00, Si01) + fp_mul(PHt01, Si11);
                            K10 = fp_mul(PHt10, Si00) + fp_mul(PHt11, Si01);
                            K11 = fp_mul(PHt10, Si01) + fp_mul(PHt11, Si11);

                            d_angle = fp_mul(K00, yx) + fp_mul(K01, yy);
                            d_bias  = fp_mul(K10, yx) + fp_mul(K11, yy);

                            st_angle      <= st_angle + d_angle;
                            st_angle_wrap <= wrap360(st_angle_wrap + d_angle);
                            st_bias       <= st_bias + d_bias;

                            KH00 = fp_mul(K00, H00) + fp_mul(K01, H10);
                            KH10 = fp_mul(K10, H00) + fp_mul(K11, H10);

                            new_P00 = fp_mul(FP_ONE - KH00, p00);
                            new_P01 = fp_mul(FP_ONE - KH00, p01);
                            new_P10 = p10 - fp_mul(KH10, new_P00);
                            new_P11 = p11 - fp_mul(KH10, new_P01);

                            p00 = new_P00; p01 = new_P01;
                            p10 = new_P10; p11 = new_P11;
                            updated = 1;
                        end
                    end
                end

                st_P00 <= p00; st_P01 <= p01;
                st_P10 <= p10; st_P11 <= p11;

                // Gravity estimate update
                if (updated) begin
                    new_g = st_gravity_est +
                        fp_mul(GRAV_UPD_ALPHA, w_centered_mag - st_gravity_est);
                    st_gravity_est <= fp_max_fn(GRAV_CLAMP_LO,
                                        fp_min_fn(GRAV_CLAMP_HI, new_g));
                end

                state <= S_DONE;
            end

            S_DONE: begin
                angle_out <= st_angle;
                done      <= 1;
                state     <= S_IDLE;
            end

            default: state <= S_IDLE;

            endcase
        end
    end

endmodule

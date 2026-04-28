// ============================================================
// FILE : ecdhe_tb.sv
// DESC : Testbench — ECDHE protocol simulation
//        Curve 1 : P-256  (secp256r1, NIST FIPS 186-4)
//        Curve 2 : Curve25519 (x25519, RFC 7748)
//
// PROTOCOL OVERVIEW:
//   1. Alice: pub_A = priv_A * G         (scalar mult on curve)
//   2. Bob:   pub_B = priv_B * G
//   3. Exchange pub_A, pub_B  (in real systems, over the wire)
//   4. Alice: shared = priv_A * pub_B    → x-coordinate
//   5. Bob:   shared = priv_B * pub_A    → x-coordinate
//   6. Assert: Alice.shared == Bob.shared  (ECDH property)
//
// NOTE: Wall-clock simulation time is ~60-180 s due to the
//       deeply unrolled Barrett+finv combinational chains.
//       This is expected for a fully combinational model.
// ============================================================
`timescale 1ns/1ps

module ecdhe_tb;

    import ecdhe_pkg::*;

    // ===========================================================
    // Test Private Keys
    // ===========================================================

    // --- P-256 ---
    localparam logic [255:0] ALICE_P256_PRIV =
        256'h519B423D715F8B581F4FA8EE59F4771A5B44C8130B4E3EACCA54A56DDA72B46;
    localparam logic [255:0] BOB_P256_PRIV   =
        256'h0F22C5D89E8E9E7C5E7C0BE57F77CE84E12A5C54E96B28AB1CC0C8B9E3C9D6C;

    // --- Curve25519 ---
    localparam logic [255:0] ALICE_25519_PRIV =
        256'hA546E36BF0527C9D3B16154B82465EDD62144C0AC1FC5A18506A2244BA449AC;
    localparam logic [255:0] BOB_25519_PRIV   =
        256'h4B66E9D4D1B4673C5AD22691957D6AF5C11B6421E0EA01D42CA4169E7918BA0D;

    // ===========================================================
    // Working Variables
    // ===========================================================
    jac_pt_t jac_alice_pub,    jac_bob_pub;
    jac_pt_t jac_alice_shared, jac_bob_shared;
    aff_pt_t alice_pub_p256,   bob_pub_p256;
    aff_pt_t alice_shared_p256, bob_shared_p256;

    logic [255:0] alice_pub_25519,    bob_pub_25519;
    logic [255:0] alice_shared_25519, bob_shared_25519;

    integer pass_count, fail_count;

    // ===========================================================
    // Helper Tasks  (simulation-only, not synthesizable — OK)
    // ===========================================================
    task automatic print_sep(input string s);
        $display("\n╔══════════════════════════════════════════════════════╗");
        $display("║  %-52s  ║", s);
        $display("╚══════════════════════════════════════════════════════╝");
    endtask

    task automatic check_equal(
        input string        test_name,
        input logic [255:0] a, b
    );
        if (a === b) begin
            $display("[PASS] %s", test_name);
            $display("       Shared secret : 0x%064h", a);
            pass_count++;
        end else begin
            $display("[FAIL] %s", test_name);
            $display("       Alice got     : 0x%064h", a);
            $display("       Bob   got     : 0x%064h", b);
            fail_count++;
        end
    endtask

    // ===========================================================
    // Main Simulation
    // ===========================================================
    initial begin
        pass_count = 0;
        fail_count = 0;

        $display("\n");
        $display("╔══════════════════════════════════════════════════════════╗");
        $display("║      ECDHE FPGA Simulation — Xilinx Vivado XSim          ║");
        $display("║      Curves: P-256 (secp256r1) | Curve25519 (x25519)     ║");
        $display("║      Package: Synthesizable Barrett + Montgomery Ladder   ║");
        $display("╚══════════════════════════════════════════════════════════╝");

        // =========================================================
        //  TEST 1 : P-256 ECDHE
        //  Ladder  : Montgomery ladder (double-and-add-always)
        //  Coords  : Jacobian (X:Y:Z),  x = X/Z², y = Y/Z³
        // =========================================================
        print_sep("TEST 1 — P-256 (secp256r1) ECDHE");

        $display("\n[1a] Alice: Q_A = priv_A * G  (Montgomery ladder, P-256) ...");
        jac_alice_pub  = p256_scalar_mult(ALICE_P256_PRIV, P256_GX, P256_GY);
        alice_pub_p256 = p256_to_affine(jac_alice_pub);
        $display("     Alice public key:");
        $display("       Qx = 0x%064h", alice_pub_p256.x);
        $display("       Qy = 0x%064h", alice_pub_p256.y);

        $display("\n[1b] Bob:   Q_B = priv_B * G  (Montgomery ladder, P-256) ...");
        jac_bob_pub  = p256_scalar_mult(BOB_P256_PRIV, P256_GX, P256_GY);
        bob_pub_p256 = p256_to_affine(jac_bob_pub);
        $display("     Bob public key:");
        $display("       Qx = 0x%064h", bob_pub_p256.x);
        $display("       Qy = 0x%064h", bob_pub_p256.y);

        $display("\n[3a] Alice: S_A = priv_A * Q_B ...");
        jac_alice_shared  = p256_scalar_mult(
                                ALICE_P256_PRIV,
                                bob_pub_p256.x, bob_pub_p256.y);
        alice_shared_p256 = p256_to_affine(jac_alice_shared);

        $display("[3b] Bob:   S_B = priv_B * Q_A ...");
        jac_bob_shared  = p256_scalar_mult(
                              BOB_P256_PRIV,
                              alice_pub_p256.x, alice_pub_p256.y);
        bob_shared_p256 = p256_to_affine(jac_bob_shared);

        $display("\n[Verify P-256 ECDHE]");
        check_equal("P-256 ECDHE — shared secret x-coordinate",
                    alice_shared_p256.x, bob_shared_p256.x);

        // =========================================================
        //  TEST 2 : Curve25519 / x25519 ECDHE
        //  Ladder  : RFC 7748 §5 Montgomery ladder (x-only)
        //  Swap    : mask-based mux (SCA-resistant, synthesizable)
        // =========================================================
        print_sep("TEST 2 — Curve25519 / x25519 ECDHE");

        $display("\n[1a] Alice: pub_A = x25519(priv_A, G) ...");
        alice_pub_25519 = x25519(ALICE_25519_PRIV, C25519_GU);
        $display("     Alice clamped key : 0x%064h", c25519_clamp(ALICE_25519_PRIV));
        $display("     Alice public  u   : 0x%064h", alice_pub_25519);

        $display("\n[1b] Bob:   pub_B = x25519(priv_B, G) ...");
        bob_pub_25519 = x25519(BOB_25519_PRIV, C25519_GU);
        $display("     Bob clamped key   : 0x%064h", c25519_clamp(BOB_25519_PRIV));
        $display("     Bob public    u   : 0x%064h", bob_pub_25519);

        $display("\n[3a] Alice: S_A = x25519(priv_A, pub_B) ...");
        alice_shared_25519 = x25519(ALICE_25519_PRIV, bob_pub_25519);

        $display("[3b] Bob:   S_B = x25519(priv_B, pub_A) ...");
        bob_shared_25519 = x25519(BOB_25519_PRIV, alice_pub_25519);

        $display("\n[Verify x25519 ECDHE]");
        check_equal("x25519 ECDHE — shared secret",
                    alice_shared_25519, bob_shared_25519);

        // =========================================================
        //  SUMMARY
        // =========================================================
        $display("\n");
        $display("╔══════════════════════════════════╗");
        $display("║         SIMULATION SUMMARY       ║");
        $display("╠══════════════════════════════════╣");
        $display("║  Tests PASSED : %-3d              ║", pass_count);
        $display("║  Tests FAILED : %-3d              ║", fail_count);
        if (fail_count == 0)
            $display("║  Overall      : ALL PASS ✓      ║");
        else
            $display("║  Overall      : FAIL ✗           ║");
        $display("╚══════════════════════════════════╝\n");

        $finish;
    end

    // ===========================================================
    // Safety Timeout (1 ms sim time)
    // ===========================================================
    initial begin
        #1_000_000;
        $display("[TIMEOUT] Simulation did not complete — possible hang.");
        $finish;
    end

endmodule : ecdhe_tb
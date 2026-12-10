/* SPDX-License-Identifier: LGPL-3.0-or-later OR GPL-2.0-or-later */

#include "cfx/blake2.h"
#include "cfx_cmd.h"
#include "cfx_hash_common.h"

static void update(void *ctx, const uint8_t *data, size_t len) {
    cfx_blake2b_update((cfx_blake2b_ctx_t *)ctx, data, len);
}

static int digest(const cfx_hash_input_t *input, const cfx_hash_options_t *options,
                  uint8_t *out) {
    cfx_blake2b_ctx_t ctx;
    int rc = cfx_blake2b_init_key(&ctx, options->length, options->key, options->key_length);
    if (rc != 0) {
        return rc;
    }
    cfx_hash_feed(input, &ctx, update);
    return cfx_blake2b_final(&ctx, out);
}

int cfx_blake2b_run(int argc, char **argv) {
    static const cfx_hash_command_t command = {
        "BLAKE2b", CFX_BLAKE2B_OUTBYTES, CFX_BLAKE2B_OUTBYTES, 0, CFX_BLAKE2B_KEYBYTES, digest
    };
    return cfx_hash_cli_run(argc, argv, &command);
}


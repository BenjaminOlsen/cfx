/* SPDX-License-Identifier: LGPL-3.0-or-later OR GPL-2.0-or-later */

#include "cfx/siphash.h"
#include "cfx_cmd.h"
#include "cfx_hash_common.h"

static void update(void *ctx, const uint8_t *data, size_t len) {
    cfx_siphash_update((cfx_siphash_ctx_t *)ctx, data, len);
}

static int digest(const cfx_hash_input_t *input, const cfx_hash_options_t *options,
                  uint8_t *out) {
    cfx_siphash_ctx_t ctx;
    cfx_siphash_init(&ctx, options->key);
    cfx_hash_feed(input, &ctx, update);

    uint64_t value = cfx_siphash_final(&ctx);
    for (size_t i = 0; i < 8; ++i) {
        out[i] = (uint8_t)(value >> (8 * i));
    }
    return 0;
}

int cfx_siphash_run(int argc, char **argv) {
    static const cfx_hash_command_t command = {"SipHash-2-4", 8, 0, 16, 16, digest};
    return cfx_hash_cli_run(argc, argv, &command);
}

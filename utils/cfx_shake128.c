/* SPDX-License-Identifier: LGPL-3.0-or-later OR GPL-2.0-or-later */

#include "cfx/sha3.h"
#include "cfx_cmd.h"
#include "cfx_hash_common.h"

static void update(void *ctx, const uint8_t *data, size_t len) {
    cfx_shake128_update((cfx_sha3_ctx_t *)ctx, data, len);
}

static int digest(const cfx_hash_input_t *input, const cfx_hash_options_t *options,
                  uint8_t *out) {
    cfx_sha3_ctx_t ctx;
    cfx_shake128_init(&ctx);
    cfx_hash_feed(input, &ctx, update);
    cfx_shake128_final(&ctx);
    cfx_shake128_squeeze(&ctx, out, options->length);
    return 0;
}

int cfx_shake128_run(int argc, char **argv) {
    static const cfx_hash_command_t command = {"SHAKE128", 32, SIZE_MAX, 0, 0, digest};
    return cfx_hash_cli_run(argc, argv, &command);
}

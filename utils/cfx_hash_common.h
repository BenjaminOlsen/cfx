/* SPDX-License-Identifier: LGPL-3.0-or-later OR GPL-2.0-or-later */

#ifndef CFX_HASH_COMMON_H
#define CFX_HASH_COMMON_H

#include <stdint.h>
#include <stdio.h>

typedef struct {
    FILE *file;
    const char *text;
} cfx_hash_input_t;

typedef struct {
    size_t length;
    uint8_t key[64];
    size_t key_length;
} cfx_hash_options_t;

typedef struct {
    const char *name;
    size_t default_length;
    size_t max_length;      /* zero for fixed-length output */
    size_t min_key_length;
    size_t max_key_length;
    int (*digest)(const cfx_hash_input_t *, const cfx_hash_options_t *, uint8_t *);
} cfx_hash_command_t;

typedef void (*cfx_hash_update_fn)(void *, const uint8_t *, size_t);

void cfx_hash_feed(const cfx_hash_input_t *input, void *ctx, cfx_hash_update_fn update);
int cfx_hash_cli_run(int argc, char **argv, const cfx_hash_command_t *command);

/* ------------------------------------------------------------------------------------ */
/* cfx hash runner boilerplate macro.
 *
 *   usage example:
 *   CFX_FIXED_HASH_RUNNER(cfx_sha512, cfx_sha512_ctx_t, "SHA-512", 64);
 */

#define CFX_FIXED_HASH_RUNNER(HASH, CTX_TYPE, LABEL, DIGEST_LEN)                        \
    static void update(void *ctx, const uint8_t *data, size_t len) {                    \
        HASH##_update((CTX_TYPE *)ctx, data, len);                                      \
    }                                                                                   \
    static int digest(const cfx_hash_input_t *input,                                    \
                      const cfx_hash_options_t *options, uint8_t *out) {                \
        CTX_TYPE ctx;                                                                   \
        (void)options;                                                                  \
        HASH##_init(&ctx);                                                              \
        cfx_hash_feed(input, &ctx, update);                                             \
        HASH##_final(&ctx, out);                                                        \
        return 0;                                                                       \
    }                                                                                   \
    int HASH##_run(int argc, char **argv) {                                             \
        static const cfx_hash_command_t command = {LABEL, DIGEST_LEN, 0, 0, 0, digest}; \
        return cfx_hash_cli_run(argc, argv, &command);                                  \
    }

#endif

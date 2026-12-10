/* SPDX-License-Identifier: LGPL-3.0-or-later OR GPL-2.0-or-later */

#include "cfx_hash_common.h"
#include "cfx/base64.h"
#include "cfx_utils_common.h"

#include <errno.h>
#include <inttypes.h>
#include <stdlib.h>
#include <string.h>

#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#endif

static void usage(const char *prog, const cfx_hash_command_t *command) {
    printf("Usage: %s [options] [file...]\n", prog);
    printf("  Compute %s digests of files or stdin.\n\n", command->name);
    printf("  -s <string>     Hash the given string\n");
    if (command->max_length) {
        printf("  -n <len>        Output length in bytes (default %zu)\n",
               command->default_length);
    }
    if (command->min_key_length) {
        printf("  -k <hex>        Required %zu-byte key\n", command->min_key_length);
    } else if (command->max_key_length) {
        printf("  -k <hex>        Optional key (up to %zu bytes)\n", command->max_key_length);
    }
    printf("  -f              Include filename in output\n");
    printf("  -x              Output as hex (default)\n");
    printf("  -b64            Output as base64\n");
    printf("  -h, --help      Show this help message\n");
}

void cfx_hash_feed(const cfx_hash_input_t *input, void *ctx, cfx_hash_update_fn update) {
    if (input->text) {
        update(ctx, (const uint8_t *)input->text, strlen(input->text));
        return;
    }

    uint8_t buf[8192];
    size_t count;
    while ((count = fread(buf, 1, sizeof(buf), input->file)) != 0) {
        update(ctx, buf, count);
    }
}

typedef struct {
    const char *text;
    const char *path;
} hash_arg_t;

static int parse_options(int argc, char **argv, const cfx_hash_command_t *command,
                         hash_arg_t *inputs, cfx_hash_options_t *options,
                         enum cfx_str_format *format, int *show_filename) {
    for (int i = 1; i < argc; ++i) {
        const char *arg = argv[i];
        if (strcmp(arg, "-s") == 0) {
            if (++i == argc) {
                fprintf(stderr, "Error: -s requires a string argument\n");
                return 1;
            }
            inputs[i].text = argv[i];
        } else if (strcmp(arg, "-x") == 0) {
            *format = CFX_STR_FMT_HEX;
        } else if (strcmp(arg, "-b64") == 0) {
            *format = CFX_STR_FMT_BASE64;
        } else if (strcmp(arg, "-f") == 0) {
            *show_filename = 1;
        } else if (command->max_length && strcmp(arg, "-n") == 0) {
            if (++i == argc) {
                fprintf(stderr, "Error: -n requires a length argument\n");
                return 1;
            }
            char *end;
            errno = 0;
            uintmax_t len = strtoumax(argv[i], &end, 10);
            if (argv[i][0] < '0' || argv[i][0] > '9' || *end != '\0' ||
                errno == ERANGE || len > command->max_length) {
                fprintf(stderr, "Error: invalid output length: %s\n", argv[i]);
                return 1;
            }
            options->length = len ? (size_t)len : command->default_length;
        } else if (command->max_key_length && strcmp(arg, "-k") == 0) {
            if (++i == argc) {
                fprintf(stderr, "Error: -k requires a hex key argument\n");
                return 1;
            }
            int len = cfx_parse_hex_auto(argv[i], options->key, command->max_key_length);
            if (len < 0) {
                fprintf(stderr, "Error: invalid hex key\n");
                return 1;
            }
            options->key_length = (size_t)len;
        } else if (arg[0] == '-' && arg[1] != '\0') {
            fprintf(stderr, "Unknown option: %s\n", arg);
            usage(argv[0], command);
            return 1;
        } else {
            inputs[i].path = arg;
        }
    }

    if (options->key_length < command->min_key_length) {
        fprintf(stderr, "Error: %s requires a %zu-byte hex key (-k)\n",
                command->name, command->min_key_length);
        return 1;
    }
    return 0;
}

static int print_base64(const uint8_t *digest, size_t length) {
    char encoded[1024];
    /* Only the last chunk may require Base64 padding. */
    const size_t chunk_size = sizeof(encoded) / 4 * 3;
    while (length > 0) {
        size_t chunk = length < chunk_size ? length : chunk_size;
        size_t encoded_length = sizeof(encoded);
        cfx_base64_encode(encoded, &encoded_length, digest, chunk);
        if (fwrite(encoded, 1, encoded_length, stdout) != encoded_length) {
            return 1;
        }
        digest += chunk;
        length -= chunk;
    }
    return 0;
}

static int print_digest(const cfx_hash_command_t *command, const cfx_hash_input_t *input,
                        const cfx_hash_options_t *options, uint8_t *digest,
                        enum cfx_str_format format, const char *path, int show_filename) {
    int rc = command->digest(input, options, digest);
    if (input->file && ferror(input->file)) {
        fprintf(stderr, "Error reading %s\n", path ? path : "stdin");
        return 1;
    }
    if (rc != 0) {
        fprintf(stderr, "Error: %s digest failed\n", command->name);
        return 1;
    }
    if (format == CFX_STR_FMT_BASE64) {
        if (print_base64(digest, options->length)) {
            return 1;
        }
    } else {
        cfx_print_hex(digest, options->length);
    }
    if (show_filename && input->file) {
        printf("  %s", path ? path : "-");
    }
    putchar('\n');
    return ferror(stdout) != 0;
}

int cfx_hash_cli_run(int argc, char **argv, const cfx_hash_command_t *command) {
    if (argc == 2 && (strcmp(argv[1], "-h") == 0 || strcmp(argv[1], "--help") == 0)) {
        usage(argv[0], command);
        return 0;
    }

    hash_arg_t *inputs = calloc((size_t)argc, sizeof(*inputs));
    if (!inputs) {
        fprintf(stderr, "Error: could not allocate input list\n");
        return 1;
    }
    cfx_hash_options_t options = {0};
    options.length = command->default_length;
    enum cfx_str_format format = CFX_STR_FMT_HEX;
    int show_filename = 0;
    if (parse_options(argc, argv, command, inputs, &options, &format, &show_filename)) {
        free(inputs);
        return 1;
    }

    uint8_t *digest = malloc(options.length);
    if (!digest) {
        fprintf(stderr, "Error: could not allocate digest buffer\n");
        free(inputs);
        return 1;
    }

    int rc = 0;
    int has_input = 0;
    for (int i = 1; i < argc; ++i) {
        if (inputs[i].text) {
            cfx_hash_input_t input = {NULL, inputs[i].text};
            has_input = 1;
            rc |= print_digest(command, &input, &options, digest, format, NULL, show_filename);
        }
    }
    for (int i = 1; i < argc; ++i) {
        const char *path = inputs[i].path;
        if (path) {
            has_input = 1;
            FILE *file = fopen(path, "rb");
            if (!file) {
                perror(path);
                rc = 1;
                continue;
            }
            cfx_hash_input_t input = {file, NULL};
            rc |= print_digest(command, &input, &options, digest, format, path, show_filename);
            fclose(file);
        }
    }
    if (!has_input) {
#ifdef _WIN32
        _setmode(_fileno(stdin), _O_BINARY);
#endif
        cfx_hash_input_t input = {stdin, NULL};
        rc = print_digest(command, &input, &options, digest, format, NULL, show_filename);
    }

    free(digest);
    free(inputs);
    return rc;
}

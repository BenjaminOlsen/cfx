/* SPDX-License-Identifier: LGPL-3.0-or-later OR GPL-2.0-or-later */

#include "cfx/sha256.h"
#include "cfx_cmd.h"
#include "cfx_hash_common.h"

CFX_FIXED_HASH_RUNNER(cfx_sha256, cfx_sha256_ctx_t, "SHA-256", 32)

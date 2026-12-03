#!/usr/bin/env bash
# ============================================================================
# 00_代理环境.sh — 全部下载脚本的公共前缀（2026-12-03 实测）
# 实测：直连 NCBI 被 RST（http:000）；代理 127.0.0.1:21080 稳定。
# 本机 curl 为 Schannel 版，必须 --ssl-no-revoke（.curlrc 不自动读）。
# 注意：本机原生 curl 的 -o 不认 MSYS 路径（exit 23 零字节），
#       所有写盘一律用 bash 重定向 >。
# ============================================================================
export HTTP_PROXY=http://127.0.0.1:21080
export HTTPS_PROXY=http://127.0.0.1:21080
CURL="curl -sL -x http://127.0.0.1:21080 --ssl-no-revoke"
CURLI="curl -sI -x http://127.0.0.1:21080 --ssl-no-revoke"
export CURL CURLI

DATA="${1:-$HOME/stad_audit_data}"
mkdir -p "$DATA"
echo "数据根目录: $DATA"

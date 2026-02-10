#!/bin/bash
#
# Copyright (C) 2024 Stefan Westerfeld
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <http://www.gnu.org/licenses/>.

source test-common.sh

TMPDIR=$(mktemp -d)
trap "rm -rf $TMPDIR" EXIT

IN_WAV="$TMPDIR/dci-in.wav"
WM_WAV="$TMPDIR/dci-wm.wav"

audiowmark test-gen-noise "$IN_WAV" 200 44100
audiowmark_add --dci-profile robust "$IN_WAV" "$WM_WAV" "$TEST_MSG"

check_transform()
{
  local label="$1"
  local infile="$2"
  local outfile="$3"
  shift 3
  "$@" || die "${label} transform failed"
  audiowmark_cmp --dci-profile robust --dci-detect-mode theater-capture "$outfile" "$TEST_MSG"
}

check_transform "resample" "$WM_WAV" "$TMPDIR/dci-resample.wav" \
  "$AUDIOWMARK" test-resample "$WM_WAV" "$TMPDIR/dci-resample.wav" 48000

check_transform "speed" "$WM_WAV" "$TMPDIR/dci-speed.wav" \
  "$AUDIOWMARK" test-change-speed "$WM_WAV" "$TMPDIR/dci-speed.wav" 1.01

if command -v sox >/dev/null 2>&1; then
  check_transform "compression" "$WM_WAV" "$TMPDIR/dci-compand.wav" \
    sox "$WM_WAV" "$TMPDIR/dci-compand.wav" compand 0.1,0.3 6:-70,-60,-20 -5 -90 0.2
  check_transform "eq" "$WM_WAV" "$TMPDIR/dci-eq.wav" \
    sox "$WM_WAV" "$TMPDIR/dci-eq.wav" equalizer 1000 1.0q +3
  check_transform "echo" "$WM_WAV" "$TMPDIR/dci-echo.wav" \
    sox "$WM_WAV" "$TMPDIR/dci-echo.wav" echo 0.8 0.88 60 0.4
else
  echo >&2 "skip compression/eq/echo: sox not available"
fi

exit 0

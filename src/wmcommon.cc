/*
 * Copyright (C) 2018-2020 Stefan Westerfeld
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.
 */

#include "wmcommon.hh"
#include "fft.hh"
#include "convcode.hh"
#include "shortcode.hh"
#include "utils.hh"

#include <algorithm>

using std::string;
using std::vector;
using std::complex;

int    Params::frames_per_bit  = 2;
double Params::water_delta     = 0.01;
bool   Params::water_delta_override = false;
bool   Params::mix             = true;
bool   Params::mix_override    = false;
bool   Params::hard            = false; // hard decode bits? (soft decoding is better)
bool   Params::snr             = false; // compute/show snr while adding watermark
bool   Params::strict          = false;
bool   Params::detect_speed    = false;
bool   Params::detect_speed_patient = false;
double Params::try_speed       = -1;
double Params::test_speed      = -1;
double Params::sync_threshold2 = 0.35;
bool   Params::sync_threshold_override = false;
int    Params::get_n_best      = 8;
bool   Params::get_n_best_override = false;
size_t Params::payload_size    = 128;
bool   Params::payload_short   = false;
int    Params::test_cut        = 0; // for sync test
bool   Params::test_no_sync    = false; // disable sync
bool   Params::test_no_limiter = false; // disable limiter
int    Params::test_truncate   = 0;
int    Params::expect_matches  = -1;
double Params::get_chunk_size  = 30;
bool   Params::frames_per_bit_override = false;
int    Params::profile_min_band = Params::min_band;
int    Params::profile_max_band = Params::max_band;
bool   Params::dynamic_strength = false;
double Params::dynamic_strength_min = 0.7;
double Params::dynamic_strength_max = 1.4;

DCIProfile Params::dci_profile = DCIProfile::LEGACY;
DCIDetectMode Params::dci_detect_mode = DCIDetectMode::NONE;
bool   Params::dci_payload_enable = false;
bool   Params::dci_payload_scramble = false;
bool   Params::dci_decode = false;
uint32_t Params::dci_theater_id = 0;
uint32_t Params::dci_time_id = 0;
uint16_t Params::dci_reel_id = 0;
bool   Params::dci_theater_set = false;
bool   Params::dci_time_set = false;
bool   Params::dci_reel_set = false;
bool   Params::dci_payload_seed_set = false;
uint32_t Params::dci_payload_seed = 0;

Format Params::input_format     = Format::AUTO;
Format Params::output_format    = Format::AUTO;

RawFormat Params::raw_input_format;
RawFormat Params::raw_output_format;

int    Params::hls_bit_rate = 0;

string Params::json_output;
string Params::input_label;
string Params::output_label;

static uint64_t
dci_seed_hash (uint32_t theater_id, uint32_t time_id, uint16_t reel_id, uint8_t profile_id)
{
  /* 64-bit FNV-1a hash; payload stores lower 32 bits for the seed field. */
  uint64_t hash = 14695981039346656037ULL; // FNV-1a 64-bit offset basis
  auto mix = [&hash] (uint64_t value, int bytes)
    {
      for (int i = bytes - 1; i >= 0; i--)
        {
          hash ^= (value >> (i * 8)) & 0xff;
          hash *= 1099511628211ULL; // FNV-1a 64-bit prime
        }
    };
  mix (theater_id, 4);
  mix (time_id, 4);
  mix (reel_id, 2);
  mix (profile_id, 1);
  return hash;
}

static uint8_t
dci_profile_id (DCIProfile profile)
{
  switch (profile)
    {
      case DCIProfile::DCI_ROBUST:
        return 1;
      case DCIProfile::DCI_INAUDIBLE:
        return 2;
      case DCIProfile::LEGACY:
        return 0;
    }
  return 0;
}

void
apply_dci_profile_settings()
{
  if (Params::dci_payload_enable && Params::dci_profile == DCIProfile::LEGACY)
    Params::dci_profile = DCIProfile::DCI_INAUDIBLE;
  if (Params::dci_profile == DCIProfile::LEGACY)
    {
      Params::dynamic_strength = false;
      Params::profile_min_band = Params::min_band;
      Params::profile_max_band = Params::max_band;
      return;
    }

  Params::dynamic_strength = true;
  Params::profile_min_band = 28; // mid-frequency emphasis for AFM profile
  Params::profile_max_band = 92;
  if (!Params::mix_override)
    Params::mix = true;
  const int min_band_range = 2 * Params::bands_per_frame + 1;
  if (Params::profile_max_band - Params::profile_min_band + 1 <= min_band_range)
    {
      warning ("audiowmark: DCI profile band range too narrow, falling back to default bands\n");
      Params::profile_min_band = Params::min_band;
      Params::profile_max_band = Params::max_band;
    }

  if (!Params::frames_per_bit_override)
    {
      Params::frames_per_bit = (Params::dci_profile == DCIProfile::DCI_ROBUST) ? 3 : 2;
    }
  if (!Params::water_delta_override)
    {
      Params::water_delta = (Params::dci_profile == DCIProfile::DCI_ROBUST) ? 0.012 : 0.0075;
    }
  if (!Params::sync_threshold_override)
    Params::sync_threshold2 = 0.3;
  if (!Params::get_n_best_override)
    Params::get_n_best = std::max (Params::get_n_best, 12); // DCI profiles favor more candidates

  if (!Params::dci_payload_seed_set && (Params::dci_theater_set || Params::dci_time_set || Params::dci_reel_set))
    {
      const uint8_t profile_id = dci_profile_id (Params::dci_profile);
      Params::dci_payload_seed = dci_seed_hash (Params::dci_theater_id, Params::dci_time_id, Params::dci_reel_id, profile_id);
      Params::dci_payload_seed_set = true;
    }
}

void
apply_dci_detection_settings()
{
  if (Params::dci_detect_mode == DCIDetectMode::NONE)
    return;

  if (!Params::detect_speed && !Params::detect_speed_patient && Params::try_speed < 0)
    {
      if (Params::dci_detect_mode == DCIDetectMode::DCI_THEATER_CAPTURE)
        Params::detect_speed_patient = true;
      else
        Params::detect_speed = true;
    }
  if (!Params::get_n_best_override)
    Params::get_n_best = std::max (Params::get_n_best, 12); // improve capture robustness
}

static void
dci_write_u32 (std::vector<unsigned char>& payload, size_t offset, uint32_t value)
{
  payload[offset + 0] = value >> 24;
  payload[offset + 1] = value >> 16;
  payload[offset + 2] = value >> 8;
  payload[offset + 3] = value;
}

static void
dci_write_u16 (std::vector<unsigned char>& payload, size_t offset, uint16_t value)
{
  payload[offset + 0] = value >> 8;
  payload[offset + 1] = value;
}

std::string
build_dci_payload_hex (const Key& key)
{
  const uint8_t profile_id = dci_profile_id (Params::dci_profile);
  uint64_t seed = Params::dci_payload_seed_set
    ? Params::dci_payload_seed
    : dci_seed_hash (Params::dci_theater_id, Params::dci_time_id, Params::dci_reel_id, profile_id);
  std::vector<unsigned char> payload (16, 0);
  dci_write_u32 (payload, 0, Params::dci_theater_id);
  dci_write_u32 (payload, 4, Params::dci_time_id);
  dci_write_u16 (payload, 8, Params::dci_reel_id);
  payload[10] = profile_id;
  payload[11] = Params::dci_payload_scramble ? 1 : 0;
  dci_write_u32 (payload, 12, seed & 0xffffffff);

  if (Params::dci_payload_scramble)
    {
      /* AES-CTR-based obfuscation for forensic payload concealment; not DRM/security. */
      Random random (key, seed, Random::Stream::dci_payload);
      for (auto& byte : payload)
        byte ^= static_cast<unsigned char> (random() & 0xff);
    }
  return vec_to_hex_str (payload);
}

bool
decode_dci_payload (const Key& key, const vector<int>& bit_vec, DciPayload& payload)
{
  if (bit_vec.size() < 128)
    return false;

  std::vector<unsigned char> bytes;
  bytes.reserve (16);
  for (size_t pos = 0; pos + 7 < 128; pos += 8)
    {
      unsigned char value = 0;
      for (size_t bit = 0; bit < 8; bit++)
        value = (value << 1) | (bit_vec[pos + bit] ? 1 : 0);
      bytes.push_back (value);
    }
  if (Params::dci_payload_scramble)
    {
      if (!Params::dci_payload_seed_set)
        {
          warning ("audiowmark: DCI payload decode requires --dci-seed when scrambling is enabled\n");
          return false;
        }
      Random random (key, Params::dci_payload_seed, Random::Stream::dci_payload);
      for (auto& byte : bytes)
        byte ^= static_cast<unsigned char> (random() & 0xff);
    }
  payload.theater_id = (uint32_t (bytes[0]) << 24)
                     | (uint32_t (bytes[1]) << 16)
                     | (uint32_t (bytes[2]) << 8)
                     | bytes[3];
  payload.time_id = (uint32_t (bytes[4]) << 24)
                  | (uint32_t (bytes[5]) << 16)
                  | (uint32_t (bytes[6]) << 8)
                  | bytes[7];
  payload.reel_id = (uint16_t (bytes[8]) << 8) | bytes[9];
  payload.profile_id = bytes[10];
  payload.flags = bytes[11];
  payload.seed = (uint32_t (bytes[12]) << 24)
               | (uint32_t (bytes[13]) << 16)
               | (uint32_t (bytes[14]) << 8)
               | bytes[15];
  return true;
}

FFTAnalyzer::FFTAnalyzer (int n_channels) :
  m_n_channels (n_channels),
  m_fft_processor (Params::frame_size)
{
  m_window = gen_normalized_window (Params::frame_size);
}

/* safe to call from any thread */
vector<float>
FFTAnalyzer::gen_normalized_window (size_t n_values)
{
  vector<float> window (n_values);

  /* generate analysis window */
  double window_weight = 0;
  for (size_t i = 0; i < n_values; i++)
    {
      const double n_values_2 = n_values / 2.0;
      const double win =  window_cos ((i - n_values_2) / n_values_2);
      window[i] = win;
      window_weight += win;
    }

  /* normalize window using window weight */
  for (size_t i = 0; i < n_values; i++)
    {
      window[i] *= 2.0 / window_weight;
    }
  return window;
}

vector<vector<complex<float>>>
FFTAnalyzer::run_fft (const vector<float>& samples, size_t start_index)
{
  assert (samples.size() >= (Params::frame_size + start_index) * m_n_channels);

  float *frame     = m_fft_processor.in();
  float *frame_fft = m_fft_processor.out();

  vector<vector<complex<float>>> fft_out;
  for (int ch = 0; ch < m_n_channels; ch++)
    {
      size_t pos = start_index * m_n_channels + ch;
      assert (pos + (Params::frame_size - 1) * m_n_channels < samples.size());

      /* deinterleave frame data and apply window */
      for (size_t x = 0; x < Params::frame_size; x++)
        {
          frame[x] = samples[pos] * m_window[x];
          pos += m_n_channels;
        }
      /* FFT transform */
      m_fft_processor.fft();

      /* complex<float> and frame_fft have the same layout in memory */
      const complex<float> *first = (complex<float> *) frame_fft;
      const complex<float> *last  = first + Params::frame_size / 2 + 1;
      fft_out.emplace_back (first, last);
    }

  return fft_out;
}

vector<vector<complex<float>>>
FFTAnalyzer::fft_range (const vector<float>& samples, size_t start_index, size_t frame_count)
{
  vector<vector<complex<float>>> fft_out;

  /* if there is not enough space for frame_count values, return an error (empty vector) */
  if (samples.size() < (start_index + frame_count * Params::frame_size) * m_n_channels)
    return fft_out;

  for (size_t f = 0; f < frame_count; f++)
    {
      const size_t frame_start = (f * Params::frame_size) + start_index;

      vector<vector<complex<float>>> frame_result = run_fft (samples, frame_start);
      for (auto& fr : frame_result)
        fft_out.emplace_back (std::move (fr));
    }
  return fft_out;
}

BitPosGen::BitPosGen (const Key& key)
{
  int frame_count = mark_data_frame_count() + mark_sync_frame_count();
  for (int i = 0; i < frame_count; i++)
    pos_vec.push_back (i);

  Random random (key, 0, Random::Stream::frame_position);
  random.shuffle (pos_vec);
}

int
BitPosGen::sync_frame (int f)
{
  assert (f >= 0 && size_t (f) < mark_sync_frame_count());
  return pos_vec[f];
}

int
BitPosGen::data_frame (int f)
{
  assert (f >= 0 && size_t (f) < mark_data_frame_count());
  return pos_vec[f + mark_sync_frame_count()];
}

size_t
mark_data_frame_count()
{
  return code_size (ConvBlockType::a, Params::payload_size) * Params::frames_per_bit;
}

size_t
mark_sync_frame_count()
{
  return Params::sync_bits * Params::sync_frames_per_bit;
}

vector<MixEntry>
gen_mix_entries (const Key& key)
{
  const int frame_count = mark_data_frame_count();
  vector<MixEntry> mix_entries (frame_count * Params::bands_per_frame);

  UpDownGen up_down_gen (key, Random::Stream::data_up_down);
  BitPosGen bit_pos_gen (key);
  int entry = 0;
  for (int f = 0; f < frame_count; f++)
    {
      const int index = bit_pos_gen.data_frame (f);
      UpDownArray up, down;
      up_down_gen.get (f, up, down);

      assert (up.size() == down.size());
      for (size_t i = 0; i < up.size(); i++)
        mix_entries[entry++] = { index, up[i], down[i] };
    }
  Random random (key, /* seed */ 0, Random::Stream::mix);
  random.shuffle (mix_entries);

  return mix_entries;
}

int
frame_count (const WavData& wav_data)
{
  return wav_data.n_values() / wav_data.n_channels() / Params::frame_size;
}

vector<int>
parse_payload (const string& bits)
{
  auto bitvec = bit_str_to_vec (bits);
  if (bitvec.empty())
    {
      error ("audiowmark: cannot parse bits '%s'\n", bits.c_str());
      return {};
    }
  if ((Params::payload_short || Params::strict) && bitvec.size() != Params::payload_size)
    {
      error ("audiowmark: number of message bits must match payload size (%zd bits)\n", Params::payload_size);
      return {};
    }
  if (bitvec.size() > Params::payload_size)
    {
      error ("audiowmark: number of bits in message '%s' larger than payload size\n", bits.c_str());
      return {};
    }
  if (bitvec.size() < Params::payload_size)
    {
      /* expand message automatically; good for testing, not so good in production (disabled by --strict) */
      vector<int> expanded_bitvec;
      for (size_t i = 0; i < Params::payload_size; i++)
        expanded_bitvec.push_back (bitvec[i % bitvec.size()]);
      bitvec = expanded_bitvec;
    }
  return bitvec;
}

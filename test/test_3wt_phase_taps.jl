# Copyright 2023-2026 Udo Schmitz
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

# file: test/test_3wt_phase_taps.jl
# purpose: tests phase-tap support on three-winding transformers:
#          create3WTWindings! keyword validation and attaching a
#          PhaseTapChangerModel to exactly one winding via phase_tap_side

function _3wt_phase_taps_fixtures()
  tmp1 = TransformerModelParameters(sn_MVA = 100.0, vk_percent = 12.0, vkr_percent = 0.5, pk_kW = 0.0, i0_percent = 0.1, p0_kW = 0.0)
  tmp2 = TransformerModelParameters(sn_MVA = 80.0, vk_percent = 12.0, vkr_percent = 0.5, pk_kW = 0.0, i0_percent = 0.1, p0_kW = 0.0)
  tmp3 = TransformerModelParameters(sn_MVA = 20.0, vk_percent = 12.0, vkr_percent = 0.5, pk_kW = 0.0, i0_percent = 0.1, p0_kW = 0.0)
  tapSettings = PowerTransformerTaps(Vn_kV = 110.0, step = 0, lowStep = -8, highStep = 8, neutralStep = 0, voltageIncrement_kV = 1.5)
  return tmp1, tmp2, tmp3, tapSettings
end

function run_3wt_phase_taps_tests()

  @testset "create3WTWindings! phase taps: one winding, shared winding, keyword validation" begin (function ()
    tmp1, tmp2, tmp3, tapSettings = _3wt_phase_taps_fixtures()
    psc = PhaseTapChangerModel(kind = :asymmetrical, step = 0, lowStep = -8, highStep = 8, neutralStep = 0, winding_connection_angle_deg = 60.0)

    # the model goes to exactly the winding named by phase_tap_side
    w1, w2, w3 = create3WTWindings!(u_kV = [110.0, 20.0, 10.0], sn_MVA = [100.0, 80.0, 20.0], addEx_Side = [tmp1, tmp2, tmp3], sh_deg = [0.0, 0.0, 0.0], tap_side = 1, tap = tapSettings, phase_tap_side = 2, phase_taps = psc)
    @test isnothing(w1.phase_taps)
    @test isnothing(w3.phase_taps)
    @test w2.phase_taps === psc

    # ratio tap and phase tap on the same winding; tap_side = 0 is the value
    # for which the winding loop keeps `tap` on winding 1
    s1, s2, s3 = create3WTWindings!(u_kV = [110.0, 20.0, 10.0], sn_MVA = [100.0, 80.0, 20.0], addEx_Side = [tmp1, tmp2, tmp3], sh_deg = [0.0, 0.0, 0.0], tap_side = 0, tap = tapSettings, phase_tap_side = 1, phase_taps = psc)
    @test !isnothing(s1.taps)
    @test !isnothing(s1.phase_taps)
    @test isnothing(s2.taps) && isnothing(s2.phase_taps)
    @test isnothing(s3.taps) && isnothing(s3.phase_taps)

    # phase_tap_side set without a model
    @test_throws ArgumentError create3WTWindings!(u_kV = [110.0, 20.0, 10.0], sn_MVA = [100.0, 80.0, 20.0], addEx_Side = [tmp1, tmp2, tmp3], sh_deg = [0.0, 0.0, 0.0], tap_side = 1, tap = tapSettings, phase_tap_side = 2)

    # model set without phase_tap_side
    @test_throws ArgumentError create3WTWindings!(u_kV = [110.0, 20.0, 10.0], sn_MVA = [100.0, 80.0, 20.0], addEx_Side = [tmp1, tmp2, tmp3], sh_deg = [0.0, 0.0, 0.0], tap_side = 1, tap = tapSettings, phase_taps = psc)

    # phase_tap_side out of range
    @test_throws ArgumentError create3WTWindings!(u_kV = [110.0, 20.0, 10.0], sn_MVA = [100.0, 80.0, 20.0], addEx_Side = [tmp1, tmp2, tmp3], sh_deg = [0.0, 0.0, 0.0], tap_side = 1, tap = tapSettings, phase_tap_side = 4, phase_taps = psc)
  end)() end
end

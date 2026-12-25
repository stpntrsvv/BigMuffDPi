#ifndef COMPOSED_FRONTEND_FIXTURE_WEACT_MID_H
#define COMPOSED_FRONTEND_FIXTURE_WEACT_MID_H

#define COMPOSED_STREAM_COUNT 256U
#define COMPOSED_Q2_DC_BASE 0.695552886F

static const float composed_a_q_bias[3] = {
    2.99652553F,
    3.44181442F,
    -0.922224879F
};

static const float composed_a_q_input[3] = {
    0.345174164F,
    0.0171726346F,
    0.0145397903F
};

static const float composed_a_q_state[3][7] = {
    {-0.345174164F, -0.346515864F, 0.0456272215F, 0.0271025039F, -0.0191958677F, 0.0F, 0.0101310406F},
    {-0.0171726346F, 0.0295682643F, -0.185801134F, -0.398279071F, -0.426180363F, 0.0F, 0.224926054F},
    {-0.0145397903F, 0.0250349678F, -0.157314792F, -0.337216407F, -0.505086839F, -1.0F, -0.229981035F}
};

static const float composed_a_influence[3][3] = {
    {3352.29102F, 104.132095F, 567.253784F},
    {1541.55896F, 2461.90674F, 12593.9824F},
    {1305.21289F, -2294.53076F, 14939.623F}
};

static const float composed_a_state_bias[7] = {
    -0.00106675876F,
    3.90802455F,
    0.000958090415F,
    0.000173315566F,
    0.922224879F,
    0.0F,
    0.0597813614F
};

static const float composed_a_state_input[7] = {
    0.000233117069F,
    -0.262466282F,
    1.62432261e-05F,
    9.6484524e-05F,
    -0.0145397903F,
    0.0F,
    3.60663616e-05F
};

static const float composed_a_state_transition[7][7] = {
    {0.999766886F, 0.000123359161F, -1.62432261e-05F, -9.64845276e-06F, 6.83370126e-06F, 0.0F, -3.60663626e-06F},
    {0.262466282F, 0.488924295F, 0.0595063493F, 0.0353466868F, -0.0250349678F, 0.0F, 0.0132127544F},
    {-1.62432261e-05F, 2.79679844e-05F, 0.999824226F, -0.000104392457F, 7.39379539e-05F, 0.0F, -3.90223795e-05F},
    {-9.6484524e-05F, 0.000166129423F, -0.00104392448F, 0.997762263F, 0.00158491719F, 0.0F, -0.000836474879F},
    {0.0145397903F, -0.0250349678F, 0.157314792F, 0.337216407F, 0.505086839F, 0.0F, 0.229981035F},
    {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 1.0F, 0.0F},
    {-3.60663616e-05F, 6.2099949e-05F, -0.00039022381F, -0.000836474879F, 0.00108091079F, 0.0F, 0.992532969F}
};

static const float composed_a_state_active[7][3] = {
    {-1.15781093F, -0.0370708779F, -0.201941535F},
    {4172.25635F, 135.807556F, 739.804016F},
    {1.45812738F, -0.401092291F, -2.1849277F},
    {8.66125584F, -8.59772301F, -46.8356133F},
    {-1305.21289F, 2294.53076F, -14925.7344F},
    {0.0F, 0.0F, -13.8888884F},
    {3.23761749F, 63.1018829F, -31.9418106F}
};

static const float composed_a_q_boundary[3] = {
    0.0101310406F,
    0.224926054F,
    -0.229981035F
};

static const float composed_a_state_boundary[7] = {
    -3.60663626e-06F,
    0.0132127544F,
    -3.90223795e-05F,
    -0.000836474879F,
    0.229981035F,
    0.0F,
    -0.00746702636F
};

static const float composed_a_drive_bias[1] = {
    4.30425787F
};

static const float composed_a_drive_input[1] = {
    0.0025967781F
};

static const float composed_a_drive_boundary[1] = {
    0.462374121F
};

static const float composed_a_drive_state[7] = {
    -0.0025967781F,
    0.00447119633F,
    -0.0280961152F,
    -0.0602261908F,
    0.0778255835F,
    0.0F,
    -0.537625909F
};

static const float composed_a_drive_active[3] = {
    233.108459F,
    4543.33594F,
    -2299.8103F
};

static const float composed_b_q_bias[1] = {
    -2.10290432F
};

static const float composed_b_q_input[1] = {
    2.42930555F
};

static const float composed_b_q_state[1][2] = {
    {-0.842567146F, -1.0F}
};

static const float composed_b_influence[1][1] = {
    {24912.4453F}
};

static const float composed_b_state_bias[2] = {
    2.10290432F,
    0.0F
};

static const float composed_b_state_input[2] = {
    -2.42930555F,
    0.0F
};

static const float composed_b_state_transition[2][2] = {
    {0.842567146F, 0.0F},
    {0.0F, 1.0F}
};

static const float composed_b_state_active[2][1] = {
    {-24898.5566F},
    {-13.8888884F}
};

static const float composed_b_q_breakpoints[6] = {
    0.0F,
    4.0F,
    8.0F,
    12.0F,
    24.0F,
    54.0F
};

static const float composed_b_q_polynomials[5][8] = {
    {2.0F, 0.5F, 1.99269104F, 1.98496211F, -0.0140861394F, -0.00958191417F, -0.00484763784F, -0.00163241685F},
    {6.0F, 0.5F, 5.69756794F, 1.53560424F, -0.271437347F, -0.0415339842F, 0.0208737031F, 0.00534463488F},
    {10.0F, 0.5F, 7.71872711F, 0.609502435F, -0.129287377F, 0.0286099818F, -0.00483595161F, 0.000207421632F},
    {18.0F, 0.166666672F, 9.08192921F, 0.605118573F, -0.162463218F, 0.0551153496F, -0.0260117427F, 0.0101401526F},
    {39.0F, 0.0666666701F, 10.2524462F, 0.504367173F, -0.121372916F, 0.0382721461F, -0.0176229421F, 0.00697274227F}
};

static const float composed_b_q_port[1] = {
    605.500427F
};

static const float composed_b_state_port[2] = {
    -605.500427F,
    0.0F
};

static const float composed_b_base_bias[1] = {
    0.679779708F
};

static const float composed_b_base_input[1] = {
    0.103655502F
};

static const float composed_b_base_port[1] = {
    -178.828629F
};

static const float composed_b_base_state[2] = {
    -0.0290254597F,
    0.0F
};

static const float composed_b_base_active[1] = {
    857.726379F
};

static const float composed_b_collector_bias[1] = {
    2.78268385F
};

static const float composed_b_collector_input[1] = {
    -2.32564998F
};

static const float composed_b_collector_port[1] = {
    -784.329102F
};

static const float composed_b_collector_state[2] = {
    0.813541651F,
    0.0F
};

static const float composed_b_collector_active[1] = {
    -24040.8301F
};

static const float composed_slow_active_bias[2] = {
    0.414720267F,
    -7.34916258F
};

static const float composed_slow_active_port[2] = {
    0.33439216F,
    0.33439216F
};

static const float composed_slow_active_state[2][4] = {
    {-0.321190923F, 0.370690674F, -0.755775869F, 0.0F},
    {-0.321190923F, 0.370690674F, -0.755775869F, -0.137346327F}
};

static const float composed_slow_active_influence[2][2] = {
    {3349.4126F, 552.402039F},
    {-12858.124F, 16242.207F}
};

static const float composed_slow_state_bias[4] = {
    -0.0233423635F,
    0.0107758911F,
    -0.00219702278F,
    0.0114455279F
};

static const float composed_slow_state_port[4] = {
    0.166231424F,
    0.0422395319F,
    0.000572441379F,
    0.0F
};

static const float composed_slow_state_transition[4][4] = {
    {0.833020329F, -0.0210112017F, -0.0137460586F, 0.0F},
    {-0.00840448122F, 0.950088203F, 0.00634580292F, 0.0F},
    {-0.000549842371F, 0.000634580269F, 0.998706222F, 0.0F},
    {0.0F, 0.0F, 0.0F, 0.998728275F}
};

static const float composed_slow_state_active[4][2] = {
    {-2.78116274F, -185.874374F},
    {1.28391063F, 85.8080292F},
    {-0.261767745F, -17.494812F},
    {19.0283089F, -19.0758801F}
};

static const float composed_slow_output_bias[1] = {
    6.10428143F
};

static const float composed_slow_output_port[1] = {
    0.0F
};

static const float composed_slow_output_state[4] = {
    0.0F,
    0.0F,
    0.0F,
    -0.678253472F
};

static const float composed_slow_output_active[2] = {
    10148.4316F,
    -10173.8027F
};

static const float composed_slow_current_bias[1] = {
    -6.99890597e-06F
};

static const float composed_slow_current_port[1] = {
    7.24326092e-05F
};

static const float composed_slow_current_state[4] = {
    -4.78746515e-05F,
    -3.04124624e-05F,
    -4.12157806e-06F,
    0.0F
};

static const float composed_slow_current_active[2] = {
    0.000833895698F,
    0.0557320267F
};

static const float composed_a_dc_state[7] = {
    -0.627634466F,
    6.48222971F,
    7.10986423F,
    -0.700245321F,
    3.80926275F,
    -3.80926275F,
    3.81395531F
};

static const float composed_b_dc_state[2] = {
    3.76102352F,
    -3.76102352F
};

static const float composed_a_dc_q[3] = {
    0.6100685F,
    0.633938313F,
    0.0F
};

static const float composed_slow_dc_state[4] = {
    3.84760332F,
    3.37703323F,
    0.356912762F,
    4.41319704F
};

static const float composed_slow_dc_q[2] = {
    0.624471009F,
    -2.77710652F
};

static const float composed_port[2] = {
    -0.00029548278F,
    7.25138161e-05F
};

static const float composed_port_history[5] = {
    -7.04356262e-06F,
    -4.79526534e-05F,
    -3.03224406e-05F,
    -4.30511818e-06F,
    -0.0F
};

#endif

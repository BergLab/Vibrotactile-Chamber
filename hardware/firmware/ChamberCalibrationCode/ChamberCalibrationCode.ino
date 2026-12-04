#include <SPI.h>

// ========================= Pin Definitions =========================
#define FSYNC_PIN        10
#define POT_CS_PIN       9
#define POT_INC_PIN      8
#define POT_UD_PIN       7
#define OUTPUT_PIN       4
#define OUTPUT_PIN2      6
#define EXPERIMENT_PIN   3

// ========================= AD9833 Constants =========================
#define AD9833_FREQ0         0x4000
#define AD9833_CTRL_B28      0x2000
#define AD9833_CTRL_SLEEP1   0x0080

SPISettings AD9833_SPI(8000000, MSBFIRST, SPI_MODE2);

// ========================= Compile-time option =========================
#define ENABLE_POT_MARKERS  1

// ========================= Frequencies =========================
const float CAL_FREQ_HZ[3] = {64.0f, 128.0f, 250.0f};
const uint8_t NUM_FREQ = 3;
const float TRAIN_FREQ_HZ = 250.0f;

// ========================= Marker + baseline =========================
const unsigned long PRE_MARKER_MS   = 500UL;
const unsigned long POST_MARKER_MS  = 500UL;
const uint8_t  MARKER_PULSES        = 5;
const unsigned long MARKER_ON_MS    = 100UL;
const unsigned long MARKER_OFF_MS   = 100UL;
const unsigned long BASELINE_MS     = 1000UL;

// ========================= Pot steps =========================
const int CAL_POT_STEPS[7] = {1, 3, 5, 10, 18, 35, 61};
const uint8_t NUM_CAL_POT  = 7;

// Train pot subset (outer loop)
const int TRAIN_POT_STEPS[3] = {3, 18, 35};
const uint8_t NUM_TRAIN_POT  = 3;

// ========================= Calibration (amplitude/frequency) =========================
const uint8_t  CAL_REPEATS = 5;
const unsigned long CAL_ON_MS  = 1000UL;  // 1 s
const unsigned long CAL_ITI_MS = 4000UL;  // 4 s between bursts and between freqs (UPDATED)

// Pot-step change gap (artefact isolation)
const unsigned long POT_GAP_MS        = 4000UL;  // 4 s total gap (UPDATED)
const unsigned long POT_CHANGE_AT_MS  = 2000UL;  // mid-gap (at 2 s) (UPDATED)

// ========================= Trains =========================
const unsigned long BURST_US   = 100000UL; // 100 ms
const uint8_t TRAIN_BURSTS     = 6;        // 6 bursts/train

const unsigned long IBI_US[4]  = {
  27500UL,    // 27.5 ms
  33350UL,    // 33.35 ms
  66670UL,    // 66.67 ms
  167000UL    // 167 ms
};
const uint8_t NUM_IBI          = 4;

const uint8_t TRAIN_REPEATS    = 5;          // trains per (pot×IBI)
const unsigned long TRAIN_ITI_MS = 4000UL;   // 4 s between trains (same pot) (UPDATED)
const unsigned long TRAIN_POT_GAP_MS = 4000UL; // 4 s gap when pot changes (UPDATED)
const unsigned long TRAIN_POT_CHANGE_AT_MS = 2000UL; // mid-gap (at 2 s) (UPDATED)
const unsigned long POST_EXPERIMENT_MS = 4000UL; // 4 s extra at the end

// ========================= Optional pot-marker packet timings =========================
// Designed to always finish before t=1.0 s so TTL is LOW during pot step.
const unsigned long PKT_HDR_ON_MS   = 100UL;
const unsigned long PKT_HDR_OFF_MS  = 100UL;
const unsigned long PKT_BIT_ON_MS   = 30UL;
const unsigned long PKT_BIT_OFF_MS  = 30UL;
const unsigned long PKT_TRAIL_OFF_MS= 100UL;

// ========================= State Machine =========================
enum State : uint8_t {
  ST_IDLE,

  ST_PRE_MARKER,
  ST_MARKER_ON,
  ST_MARKER_OFF,
  ST_POST_MARKER,
  ST_BASELINE,

  // Calibration
  ST_CAL_ON,
  ST_CAL_ITI,        // 4 s between bursts or between freqs
  ST_CAL_POT_GAP,    // 4 s gap for pot change 

  // Trains
  ST_TRAIN_BURST_ON,
  ST_TRAIN_BURST_OFF,
  ST_TRAIN_ITI,      // 4 s between trains 
  ST_TRAIN_POT_GAP,  // 4 s gap for pot change 

  ST_POST_EXPERIMENT_WAIT, // 4 s delay keeping EXPERIMENT_PIN HIGH

  ST_DONE
};

State state = ST_IDLE;
bool running = false;

// Timing
unsigned long tStateStart_ms = 0;
unsigned long tStateStart_us = 0;

// Marker index
uint8_t markerPulseIdx = 0;

// AD9833 state
uint16_t currentControlRegister = AD9833_CTRL_B28;
bool ddsAwake = false;

// Pot state
int currentPotStep = 0;

// Calibration indices
uint8_t calPotIdx  = 0; // 0..6
uint8_t calFreqIdx = 0; // 0..2
uint8_t calRepIdx  = 0; // 0..9

// Calibration transition bookkeeping
int nextPotTarget = 0;
bool transitionToTrains = false;
bool potChangeDone = false;

// Train indices
uint8_t trainPotIdx   = 0; // 0..2
uint8_t trainIbiIdx   = 0; // 0..3
uint8_t trainRepIdx   = 0; // 0..4
uint8_t trainBurstIdx = 0; // 0..5

bool trainPotChangePending = false;
int  trainNextPotTarget = 0;

// ========================= Helpers =========================
static inline unsigned long elapsed_ms(unsigned long start) { return (unsigned long)(millis() - start); }
static inline unsigned long elapsed_us(unsigned long start) { return (unsigned long)(micros() - start); }

// ========================= AD9833 helpers =========================
void writeAD9833(uint16_t data) {
  SPI.beginTransaction(AD9833_SPI);
  digitalWrite(FSYNC_PIN, LOW);
  SPI.transfer16(data);
  digitalWrite(FSYNC_PIN, HIGH);
  SPI.endTransaction();
}
void writeFrequency(float frequency) {
  uint32_t freqWord = (uint32_t)((frequency * 268435456.0) / 25000000.0);
  uint16_t lsb = (uint16_t)(freqWord & 0x3FFF) | AD9833_FREQ0;
  uint16_t msb = (uint16_t)((freqWord >> 14) & 0x3FFF) | AD9833_FREQ0;
  writeAD9833(lsb);
  writeAD9833(msb);
}
void enterSleep1() {
  if (!ddsAwake) return;
  currentControlRegister |= AD9833_CTRL_SLEEP1;
  writeAD9833(currentControlRegister);
  ddsAwake = false;
}
void exitSleep1() {
  if (ddsAwake) return;
  currentControlRegister &= ~AD9833_CTRL_SLEEP1;
  writeAD9833(currentControlRegister);
  ddsAwake = true;
}

// ========================= Pot helpers =========================
void resetPotToZero() {
  digitalWrite(POT_CS_PIN, LOW);
  digitalWrite(POT_UD_PIN, LOW);
  for (int i = 0; i < 105; i++) {
    digitalWrite(POT_INC_PIN, HIGH); delayMicroseconds(2);
    digitalWrite(POT_INC_PIN, LOW);  delayMicroseconds(2);
  }
  digitalWrite(POT_CS_PIN, HIGH);
  currentPotStep = 0;
}
void setPotImmediate(int target) {
  target = constrain(target, 0, 99);
  if (target == currentPotStep) return;

  int steps = abs(target - currentPotStep);
  bool up = (target > currentPotStep);

  digitalWrite(POT_CS_PIN, LOW);
  digitalWrite(POT_UD_PIN, up ? HIGH : LOW);
  for (int i = 0; i < steps; i++) {
    digitalWrite(POT_INC_PIN, HIGH); delayMicroseconds(2);
    digitalWrite(POT_INC_PIN, LOW);  delayMicroseconds(2);
  }
  digitalWrite(POT_CS_PIN, HIGH);
  currentPotStep = target;
}

// ========================= TTL / stim gating =========================
void stimOn() {
  exitSleep1();
  digitalWrite(OUTPUT_PIN, HIGH);
  digitalWrite(OUTPUT_PIN2, HIGH);
}
void stimOff() {
  enterSleep1();
  digitalWrite(OUTPUT_PIN, LOW);
  digitalWrite(OUTPUT_PIN2, LOW);
}
// TTL-only helpers (DDS stays asleep)
void ttlHighOnly() { digitalWrite(OUTPUT_PIN, HIGH); digitalWrite(OUTPUT_PIN2, HIGH); }
void ttlLowOnly()  { digitalWrite(OUTPUT_PIN, LOW);  digitalWrite(OUTPUT_PIN2, LOW);  }

// ========================= Pot-step -> code for TTL-only pot markers =========================
#if ENABLE_POT_MARKERS
uint8_t potStepToCode(int step) {
  for (uint8_t i = 0; i < NUM_CAL_POT; i++) {
    if (CAL_POT_STEPS[i] == step) return (uint8_t)(i + 1); // 1..7
  }
  return 0;
}
struct PotPkt {
  bool active = false;
  uint8_t stage = 0;       // 0=hdr_on,1=hdr_off,2=bit_on,3=bit_off,4=trail_off
  uint8_t pulsesLeft = 0;  // N
  unsigned long t0_ms = 0;
} potpkt;

void potpkt_begin(uint8_t codeN) {
  potpkt.active = true;
  potpkt.stage = 0;
  potpkt.pulsesLeft = codeN;
  potpkt.t0_ms = millis();
  ttlHighOnly();
}

void potpkt_update() {
  if (!potpkt.active) return;

  unsigned long e = elapsed_ms(potpkt.t0_ms);

  switch (potpkt.stage) {
    case 0: // header HIGH
      if (e >= PKT_HDR_ON_MS) {
        ttlLowOnly(); potpkt.stage = 1; potpkt.t0_ms = millis();
      }
      break;

    case 1: // header LOW
      if (e >= PKT_HDR_OFF_MS) {
        if (potpkt.pulsesLeft == 0) {
          potpkt.stage = 4; potpkt.t0_ms = millis();
        } else {
          ttlHighOnly(); potpkt.stage = 2; potpkt.t0_ms = millis();
        }
      }
      break;

    case 2: // bit HIGH
      if (e >= PKT_BIT_ON_MS) {
        ttlLowOnly(); potpkt.stage = 3; potpkt.t0_ms = millis();
      }
      break;

    case 3: // bit LOW
      if (e >= PKT_BIT_OFF_MS) {
        if (potpkt.pulsesLeft > 0) potpkt.pulsesLeft--;
        if (potpkt.pulsesLeft == 0) {
          potpkt.stage = 4; potpkt.t0_ms = millis();
        } else {
          ttlHighOnly(); potpkt.stage = 2; potpkt.t0_ms = millis();
        }
      }
      break;

    case 4: // trailer LOW
      if (e >= PKT_TRAIL_OFF_MS) {
        potpkt.active = false;
        ttlLowOnly();
      }
      break;
  }
}
#endif

// ========================= Run control =========================
void startRun() {
  stimOff();
  resetPotToZero();
  writeFrequency(CAL_FREQ_HZ[0]);
  enterSleep1();

  digitalWrite(EXPERIMENT_PIN, HIGH);

  markerPulseIdx = 0;

  // Set first pot step during marker/baseline
  calPotIdx = 0;
  calFreqIdx = 0;
  calRepIdx = 0;
  setPotImmediate(CAL_POT_STEPS[0]);

  // Train init (later)
  trainPotIdx = 0; trainIbiIdx = 0; trainRepIdx = 0; trainBurstIdx = 0;
  trainPotChangePending = false;

  running = true;
  state = ST_PRE_MARKER;
  tStateStart_ms = millis();
}

void stopRun() {
  running = false;
  stimOff();
  enterSleep1();
  resetPotToZero();
  ttlLowOnly();
  digitalWrite(EXPERIMENT_PIN, LOW);
  state = ST_IDLE;
}

void finishRun() {
  stimOff();
  enterSleep1();
  digitalWrite(EXPERIMENT_PIN, LOW);
  running = false;
  state = ST_DONE;
}

// ========================= Marker update =========================
void updateMarker() {
  unsigned long now_ms = millis();

  if (state == ST_PRE_MARKER) {
    if (elapsed_ms(tStateStart_ms) >= PRE_MARKER_MS) {
      markerPulseIdx = 0;
      state = ST_MARKER_ON;
      ttlHighOnly();
      tStateStart_ms = now_ms;
    }
    return;
  }

  if (state == ST_MARKER_ON) {
    if (elapsed_ms(tStateStart_ms) >= MARKER_ON_MS) {
      ttlLowOnly();
      markerPulseIdx++;
      if (markerPulseIdx >= MARKER_PULSES) {
        state = ST_POST_MARKER;
      } else {
        state = ST_MARKER_OFF;
      }
      tStateStart_ms = now_ms;
    }
    return;
  }

  if (state == ST_MARKER_OFF) {
    if (elapsed_ms(tStateStart_ms) >= MARKER_OFF_MS) {
      state = ST_MARKER_ON;
      ttlHighOnly();
      tStateStart_ms = now_ms;
    }
    return;
  }

  if (state == ST_POST_MARKER) {
    if (elapsed_ms(tStateStart_ms) >= POST_MARKER_MS) {
      state = ST_BASELINE;
      tStateStart_ms = now_ms;
      stimOff();
    }
    return;
  }
}

// ========================= Train condition advance (pot → IBI → rep) =========================
bool advanceTrainIndices() {
  trainRepIdx++;
  if (trainRepIdx >= TRAIN_REPEATS) {
    trainRepIdx = 0;
    trainIbiIdx++;
    if (trainIbiIdx >= NUM_IBI) {
      trainIbiIdx = 0;
      trainPotIdx++;
      if (trainPotIdx >= NUM_TRAIN_POT) return false;

      trainPotChangePending = true;
      trainNextPotTarget = TRAIN_POT_STEPS[trainPotIdx];
    }
  }
  return true;
}

// ========================= Main update =========================
void updateRun() {
  if (!running) return;

  // Marker
  if (state == ST_PRE_MARKER || state == ST_MARKER_ON || state == ST_MARKER_OFF || state == ST_POST_MARKER) {
    updateMarker();
    return;
  }

  // Baseline
  if (state == ST_BASELINE) {
    if (elapsed_ms(tStateStart_ms) >= BASELINE_MS) {
      state = ST_CAL_ON;
      tStateStart_ms = millis();
      stimOn();
    }
    return;
  }

  // ========================= Calibration block =========================
  if (state == ST_CAL_ON) {
    if (elapsed_ms(tStateStart_ms) >= CAL_ON_MS) {
      stimOff();

      // Decide what comes next
      if (calRepIdx < (CAL_REPEATS - 1)) {
        // More repeats at same (pot,freq)
        calRepIdx++;
        state = ST_CAL_ITI;
        tStateStart_ms = millis();
      } else {
        // Finished 10 bursts at this frequency
        calRepIdx = 0;

        if (calFreqIdx < (NUM_FREQ - 1)) {
          // Next frequency at same pot
          calFreqIdx++;
          writeFrequency(CAL_FREQ_HZ[calFreqIdx]); // change during TTL low
          state = ST_CAL_ITI;
          tStateStart_ms = millis();
        } else {
          // Finished all 3 frequencies at this pot
          calFreqIdx = 0;

          // Next pot target
          if (calPotIdx < (NUM_CAL_POT - 1)) {
            transitionToTrains = false;
            nextPotTarget = CAL_POT_STEPS[calPotIdx + 1];
          } else {
            // transition to trains: pot must go to 3, freq fixed at 250
            transitionToTrains = true;
            nextPotTarget = TRAIN_POT_STEPS[0];
            writeFrequency(TRAIN_FREQ_HZ);
          }

          // reset freq to 64 for next pot's calibration
          if (!transitionToTrains) writeFrequency(CAL_FREQ_HZ[0]);

          potChangeDone = false;
          state = ST_CAL_POT_GAP;
          tStateStart_ms = millis();

          #if ENABLE_POT_MARKERS
          uint8_t code = potStepToCode(nextPotTarget);
          potpkt_begin(code); // TTL-only, DDS asleep
          #endif
        }
      }
    }
    return;
  }

  if (state == ST_CAL_ITI) {
    if (elapsed_ms(tStateStart_ms) >= CAL_ITI_MS) {
      state = ST_CAL_ON;
      tStateStart_ms = millis();
      stimOn();
    }
    return;
  }

  if (state == ST_CAL_POT_GAP) {
    unsigned long e = elapsed_ms(tStateStart_ms);

    #if ENABLE_POT_MARKERS
    potpkt_update(); // TTL-only packet runs inside the gap
    #endif

    // Pot step at mid-gap
    if (!potChangeDone && e >= POT_CHANGE_AT_MS) {
      setPotImmediate(nextPotTarget);
      potChangeDone = true;
      ttlLowOnly(); // keep TTL low at the actual pot step moment
    }

    if (e >= POT_GAP_MS) {
      if (!transitionToTrains) {
        // Next pot in calibration
        calPotIdx++;
        calFreqIdx = 0;
        calRepIdx = 0;
        state = ST_CAL_ON;
        tStateStart_ms = millis();
        stimOn();
      } else {
        // Start train block (pot already set to 3 during this gap)
        trainPotIdx = 0; trainIbiIdx = 0; trainRepIdx = 0; trainBurstIdx = 0;
        trainPotChangePending = false;
        writeFrequency(TRAIN_FREQ_HZ);

        state = ST_TRAIN_BURST_ON;
        tStateStart_us = micros();
        stimOn();
      }
    }
    return;
  }

  // ========================= Train block =========================
  if (state == ST_TRAIN_BURST_ON) {
    if (elapsed_us(tStateStart_us) >= BURST_US) {
      stimOff();
      trainBurstIdx++;

      if (trainBurstIdx >= TRAIN_BURSTS) {
        // Train complete
        bool ok = advanceTrainIndices();
        if (!ok) { 
          // Stop stimulation, but keep EXPERIMENT_PIN HIGH and transition to the wait state
          stimOff(); 
          state = ST_POST_EXPERIMENT_WAIT;
          tStateStart_ms = millis();
          return; 
        }

        trainBurstIdx = 0;

        if (trainPotChangePending) {
          // gap for pot change
          tStateStart_ms = millis();
          potChangeDone = false;

          #if ENABLE_POT_MARKERS
          uint8_t code = potStepToCode(trainNextPotTarget);
          potpkt_begin(code); // TTL-only
          #endif

          state = ST_TRAIN_POT_GAP;
        } else {
          // ITI between trains (same pot)
          state = ST_TRAIN_ITI;
          tStateStart_ms = millis();
        }
      } else {
        // IBI between bursts
        state = ST_TRAIN_BURST_OFF;
        tStateStart_us = micros();
      }
    }
    return;
  }

  if (state == ST_TRAIN_BURST_OFF) {
    unsigned long ibi = IBI_US[trainIbiIdx];
    if (elapsed_us(tStateStart_us) >= ibi) {
      state = ST_TRAIN_BURST_ON;
      tStateStart_us = micros();
      stimOn();
    }
    return;
  }

  if (state == ST_TRAIN_ITI) {
    if (elapsed_ms(tStateStart_ms) >= TRAIN_ITI_MS) {
      state = ST_TRAIN_BURST_ON;
      tStateStart_us = micros();
      stimOn();
    }
    return;
  }

  if (state == ST_TRAIN_POT_GAP) {
    unsigned long e = elapsed_ms(tStateStart_ms);

    #if ENABLE_POT_MARKERS
    potpkt_update();
    #endif

    if (!potChangeDone && e >= TRAIN_POT_CHANGE_AT_MS) {
      setPotImmediate(trainNextPotTarget);
      potChangeDone = true;
      trainPotChangePending = false;
      ttlLowOnly();
    }

    if (e >= TRAIN_POT_GAP_MS) {
      state = ST_TRAIN_BURST_ON;
      tStateStart_us = micros();
      stimOn();
    }
    return;
  }

  // ========================= Post Experiment Wait =========================
  if (state == ST_POST_EXPERIMENT_WAIT) {
    if (elapsed_ms(tStateStart_ms) >= POST_EXPERIMENT_MS) {
      // 4 seconds have passed, now drop the EXPERIMENT_PIN and finish
      finishRun(); 
    }
    return;
  }

}

// ========================= Serial commands =========================
char cmdBuf[40];
uint8_t cmdLen = 0;

void handleCommandLine(const char* cmd) {
  if (strcmp(cmd, "BERG_START_EXPERIMENT") == 0) {
    if (!running) startRun();
  } else if (strcmp(cmd, "STOP_EXPERIMENT") == 0) {
    stopRun();
  }
}

void pollSerial() {
  while (Serial.available() > 0) {
    char c = (char)Serial.read();
    if (c == '\n' || c == '\r') {
      if (cmdLen > 0) {
        cmdBuf[cmdLen] = '\0';
        handleCommandLine(cmdBuf);
        cmdLen = 0;
      }
    } else {
      if (cmdLen < (sizeof(cmdBuf) - 1)) cmdBuf[cmdLen++] = c;
    }
  }
}

// ========================= Setup / Loop =========================
void setup() {
  Serial.begin(115200);
  SPI.begin();

  pinMode(FSYNC_PIN, OUTPUT);        digitalWrite(FSYNC_PIN, HIGH);

  pinMode(POT_CS_PIN, OUTPUT);       digitalWrite(POT_CS_PIN, HIGH);
  pinMode(POT_INC_PIN, OUTPUT);
  pinMode(POT_UD_PIN, OUTPUT);

  pinMode(OUTPUT_PIN, OUTPUT);       digitalWrite(OUTPUT_PIN, LOW);
  pinMode(OUTPUT_PIN2, OUTPUT);      digitalWrite(OUTPUT_PIN2, LOW);

  pinMode(EXPERIMENT_PIN, OUTPUT);   digitalWrite(EXPERIMENT_PIN, LOW);

  // Start DDS asleep
  writeAD9833(AD9833_CTRL_B28 | AD9833_CTRL_SLEEP1);
  resetPotToZero();
  writeFrequency(CAL_FREQ_HZ[0]);
  enterSleep1();
}

void loop() {
  pollSerial();
  updateRun();
}
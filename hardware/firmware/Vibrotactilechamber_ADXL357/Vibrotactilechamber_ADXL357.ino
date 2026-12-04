// ADXL357 -> Portenta C33 (4kHz High-Speed Version)

#include <Arduino.h>
#include <SPI.h>

// -------- Pins --------
static const int ADXL_CS    = 7;
static const int ADXL_DRDY  = A0;
static const int R4_STIM_IN = 12;  // TTL Marker from Intan/Stim
static const int PIN_TX_GATE = 13; // Control Switch: HIGH=Record, LOW=Standby

// -------- LED Definitions --------
#ifndef LEDR
  #define LEDR LED_BUILTIN
  #define LEDG LED_BUILTIN
  #define LEDB LED_BUILTIN
#endif

// -------- Settings --------
#define SERIAL_BAUD     2000000UL
#define SCK_HZ          10000000UL
SPISettings adxlSPI(SCK_HZ, MSBFIRST, SPI_MODE0);

// -------- ADXL Registers --------
#define REG_DEVID_AD    0x00
#define REG_PARTID      0x02
#define REG_XDATA3      0x08
#define REG_FILTER      0x28
#define REG_RANGE       0x2C
#define REG_POWER_CTL   0x2D
#define REG_RESET       0x2F

// -------- Flags --------
#define FLAG_STIM_ON    0x01
#define FLAG_OVERFLOW   0x04
#define FLAG_USING_DRDY 0x08

// -------- Ring Buffer --------
struct Sample {
  uint32_t t_us;     // Relative timestamp
  uint8_t  xyz[9];
  uint8_t  flags;
  uint32_t seq;
};

// Buffer 2s at 4kHz
constexpr size_t RB_CAP = 8192;  // must be power-of-two
static Sample rb[RB_CAP];
static volatile uint16_t rb_head = 0, rb_tail = 0;
static volatile bool overflow_flag = false;

static volatile uint32_t drdy_backlog_count = 0;

static inline void rb_reset(){
  rb_head = 0;
  rb_tail = 0;
  overflow_flag = false;
}

static inline void rb_push(const Sample& s){
  uint16_t n = (uint16_t)(rb_head + 1u) & (RB_CAP - 1);
  if (n == rb_tail){
    overflow_flag = true;
    rb_tail = (uint16_t)((rb_tail + 1u) & (RB_CAP - 1));
  }
  rb[rb_head] = s;
  rb_head = n;
}

static inline bool rb_pop(Sample& s){
  if (rb_tail == rb_head) return false;
  s = rb[rb_tail];
  rb_tail = (uint16_t)((rb_tail + 1u) & (RB_CAP - 1));
  return true;
}

// -------- Globals for State --------
static volatile bool drdy_flag = false;
static volatile uint32_t drdy_raw_t = 0;
static volatile uint8_t stim_latch = 0;

// Session Management
static volatile bool is_recording = false;
static uint32_t session_start_time = 0;
static uint32_t session_seq = 0;

// -------- Helpers --------
static uint16_t crc16_update(uint16_t crc, const uint8_t* data, size_t len){
  while (len--){
    crc ^= *data++;
    for (uint8_t k=0;k<8;k++) crc = (crc & 1) ? (crc >> 1) ^ 0xA001u : (crc >> 1);
  }
  return crc;
}

static inline void adxl_write8(uint8_t reg, uint8_t val){
  SPI.beginTransaction(adxlSPI);
  digitalWrite(ADXL_CS, LOW);
  SPI.transfer((reg << 1) & 0xFE); SPI.transfer(val);
  digitalWrite(ADXL_CS, HIGH);
  SPI.endTransaction();
}

static inline uint8_t adxl_read8(uint8_t reg){
  SPI.beginTransaction(adxlSPI);
  digitalWrite(ADXL_CS, LOW);
  SPI.transfer((reg << 1) | 0x01); uint8_t v = SPI.transfer(0x00);
  digitalWrite(ADXL_CS, HIGH);
  SPI.endTransaction();
  return v;
}

static inline void adxl_readN(uint8_t startReg, uint8_t* buf, size_t n){
  SPI.beginTransaction(adxlSPI);
  digitalWrite(ADXL_CS, LOW);
  SPI.transfer((startReg << 1) | 0x01);
  for (size_t i=0;i<n;i++) buf[i] = SPI.transfer(0x00);
  digitalWrite(ADXL_CS, HIGH);
  SPI.endTransaction();
}

// ISR stays minimal — timestamp + latch TTL + set flag
void on_drdy(){
  if (drdy_flag) {
    overflow_flag = true;
    drdy_backlog_count++;
  }

  drdy_raw_t = micros();
  stim_latch = digitalRead(R4_STIM_IN) ? 0x01 : 0x00;
  drdy_flag  = true;
}

// -------- Frame Writer --------
static inline void write_frame(const Sample& s){
  uint8_t f[23];
  f[0]=0xA5; f[1]=0x5A;
  f[2]=(uint8_t)(s.seq>>24); f[3]=(uint8_t)(s.seq>>16); f[4]=(uint8_t)(s.seq>>8); f[5]=(uint8_t)s.seq;
  f[6]=(uint8_t)(s.t_us>>24); f[7]=(uint8_t)(s.t_us>>16); f[8]=(uint8_t)(s.t_us>>8); f[9]=(uint8_t)s.t_us;
  memcpy(&f[10], s.xyz, 9);
  f[19]= s.flags;
  uint16_t crc = crc16_update(0xFFFF, &f[2], 18);
  f[20]=(uint8_t)(crc>>8); f[21]=(uint8_t)crc; f[22]=0x55;
  Serial.write(f, sizeof(f));
}

static inline void service_drdy(){
  bool have_drdy = false;
  uint32_t t_raw = 0;
  uint8_t stim = 0;
  bool of = false;

  noInterrupts();
  if (drdy_flag){
    have_drdy = true;
    drdy_flag = false;
    t_raw = drdy_raw_t;
    stim = stim_latch;
    of = overflow_flag;
    overflow_flag = false;
  }
  interrupts();

  if (have_drdy){
    // Always read sensor to clear DRDY (even if not recording)
    uint8_t d[9];
    adxl_readN(REG_XDATA3, d, 9);

    if (is_recording) {
      Sample s;
      s.t_us  = (uint32_t)(t_raw - session_start_time);
      memcpy(s.xyz, d, 9);
      s.seq   = session_seq++;
      s.flags = (stim ? FLAG_STIM_ON : 0) | (of ? FLAG_OVERFLOW : 0) | FLAG_USING_DRDY;
      rb_push(s);
    }
  }
}

// -------- Setup --------
void setup(){
  pinMode(ADXL_CS, OUTPUT); digitalWrite(ADXL_CS, HIGH);
  pinMode(ADXL_DRDY, INPUT);
  pinMode(R4_STIM_IN, INPUT);
  pinMode(PIN_TX_GATE, INPUT);

  pinMode(LEDR, OUTPUT); pinMode(LEDG, OUTPUT); pinMode(LEDB, OUTPUT);
  digitalWrite(LEDR, HIGH); digitalWrite(LEDG, HIGH); digitalWrite(LEDB, HIGH);

  SPI.begin();
  Serial.begin(SERIAL_BAUD);
  while (!Serial && millis() < 2000);

  adxl_write8(REG_RESET, 0x52); delay(10);
  if (adxl_read8(REG_DEVID_AD) != 0xAD) {
    digitalWrite(LEDR, LOW); while(1); // ERROR
  }

  adxl_write8(REG_POWER_CTL, 0x01);       // Standby
  adxl_write8(REG_RANGE, 0x82);           // 20g
  adxl_write8(REG_FILTER, 0x00);          // 4kHz ODR
  adxl_write8(REG_POWER_CTL, 0x00);       // Measure
  delay(10);

  attachInterrupt(digitalPinToInterrupt(ADXL_DRDY), on_drdy, RISING);

  noInterrupts();
  is_recording = false;
  rb_reset();
  drdy_flag = false;
  interrupts();
}

// -------- Main Loop --------
void loop(){
  // 1. Check Recording State
  bool gate_high = (digitalRead(PIN_TX_GATE) == HIGH);

  if (gate_high && !is_recording) {
    uint32_t now = micros();
    noInterrupts();
    is_recording = true;
    session_start_time = now;
    session_seq = 0;
    rb_reset();
    drdy_flag = false;
    drdy_backlog_count = 0;  
    interrupts();
  } else if (!gate_high && is_recording) {
    noInterrupts();
    is_recording = false;
    rb_reset();
    interrupts();
  }

  // 2. High Priority: Service DRDY immediately
  service_drdy();

  // 3. LED Logic
  if (is_recording) {
    digitalWrite(LEDB, LOW); digitalWrite(LEDG, HIGH);
  } else {
    digitalWrite(LEDB, HIGH); digitalWrite(LEDG, LOW);
  }

  // 4. Drain ring buffer to Serial
  if (is_recording) {
    while (true) {
      service_drdy();

      
      if (Serial.availableForWrite() < 23) break;

      // Pop and send one frame
      Sample out;
      if (!rb_pop(out)) break;  // ring buffer empty, nothing to send
      write_frame(out);
    }
  }
}

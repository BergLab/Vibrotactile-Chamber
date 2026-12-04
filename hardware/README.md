# Chamber components and connections

Component and signal inventory for the prototype described in Figure 1 and modeled in [cad/AFIT-DMK-001776.stp](cad/AFIT-DMK-001776.stp). Dimensions in millimeters.

| Component | Quantity | Role |
|---|---:|---|
| Tectonic Elements TEBM65C20F-8 actuator | 4 | Drives the platform through spacers. Each actuator has a nominal impedance of 8 Ω. |
| Aluminum baseplate and risers | 1 assembly | Supports the actuators and the separate enclosure side supports. |
| Reinforced carbon-fiber laminate | 1 | 3 mm platform with a central opening. |
| PMMA contact plate | 1 | 10 mm transparent plate covering the central opening in the laminate to form the animal contact surface. |
| Open-topped polycarbonate enclosure | 1 | 250 × 120 inner footprint with 300 walls; adjustable side supports keep the walls clear of the vibrating platform. |
| Ventral mirror | 1 | Angled at 45° beneath the transparent floor to provide the ventral camera view. |
| Arduino UNO R4 WiFi | 1 | Receives PC 1 commands over USB and controls stimulation and timing. |
| AD9833 waveform generator and X9C103S digital potentiometer | 1 each | Generates the carrier and sets its amplitude before amplification. |
| TPA3116D2-based amplifier | 1 | Drives four parallel actuators at a fixed gain. The nominal combined load is 2 Ω. |
| RS PRO switch-mode power supply | 1 | 24 V DC, 6.5 A, 156 W, supplies the amplifier. |
| ADXL357 and Arduino Portenta C33 | 1 each | Acquires triaxial acceleration and streams data to PC 1. |

The validation recordings also used a Neuropixels 2.0 probe with a OneBox and a Basler a2A1920-160ucPRO camera.

## Connections 

| Source | Destination or signal | Firmware assignment |
|---|---|---|
| UNO R4 | AD9833 serial data and clock, frame select | Hardware SPI, D10 frame select |
| UNO R4 | X9C103S CS, INC, U/D | D9, D8, D7 respectively |
| UNO R4 | Session gate (Experiment ON) | D3 output |
| UNO R4 | Duplicated burst markers | D4 and D6 outputs |
| Portenta C33 | Session gate and burst marker | D13 and D12 inputs respectively |
| Portenta C33 | ADXL357 readout | Hardware SPI, D7 chip select, A0 data ready |

The analog path runs from the AD9833 output through the amplitude divider to the amplifier input, then to the four actuators in parallel. The shared timing signals reach the acquisition controller and the OneBox. A separate 100 Hz trigger drove the camera in the live experiment. The two sketches here provide the calibration protocol and a compatible acquisition implementation.

The pin assignments above are those set in the supplied firmware.

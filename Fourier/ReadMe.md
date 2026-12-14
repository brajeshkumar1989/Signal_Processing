<!-- @format -->

# Fourier Analysis: From Sound Waves to Wireless Receivers

A practical, beginner-friendly companion to **Fourier_Explained_For_Young_Learners.pptx**.

## The big idea

Imagine listening to a musical chord. Your ear hears one sound, but several notes contribute to it. A Fourier representation describes **which oscillations make up the signal, how strong they are, and how they line up in time (phase)**.

- **Time domain:** How does the signal change as time passes?
- **Frequency domain:** Which frequencies contribute, with what amplitudes and phases?
- **Fourier transform (FT):** Converts a time-domain description to a frequency-domain description.
- **Inverse Fourier transform (IFT):** Combines the frequency components to recover a time-domain description.
- **Fourier series (FS):** Expresses a periodic signal as a sum of discrete, harmonically related oscillations.

**Important:** A Fourier transform does not magically identify which component is _wanted_. The receiver or system designer must know what to retain, and interference can overlap useful frequencies.

## 1. Begin with one sine wave

Consider

```text
x(t) = cos(2*pi*50*t)
```

Here `t` is in seconds, and `50` is the frequency in hertz (cycles per second). The period is `1/50 = 0.02 seconds = 20 ms`.

The wave already has a single physical oscillation frequency. In a **two-sided** Fourier transform, an ideal cosine extending forever appears as impulses at **+50 Hz and -50 Hz**, each with weight 1/2. The negative-frequency term is not a second audible tone: it is part of the complex-exponential representation of a real cosine.

For a finite recorded segment, the FFT instead samples a finite-duration spectrum; peaks may spread across bins because of windowing and spectral leakage.

## 2. Mix several waves: a receiver example

Imagine a toy received signal:

```text
r(t) = cos(2*pi*50*t)
     + 0.55*cos(2*pi*120*t + 0.7)
     + 0.12*sin(2*pi*430*t)
```

Interpretation:

| Component                             | Meaning in this toy example                                         |
| ------------------------------------- | ------------------------------------------------------------------- |
| 50 Hz, amplitude 1                    | Desired tone                                                        |
| 120 Hz, amplitude 0.55, phase 0.7 rad | Interfering tone                                                    |
| 430 Hz, amplitude 0.12                | An unwanted high-frequency tone used as a simple stand-in for noise |

In time, these overlap into one waveform. In frequency, they appear as separate components (and their negative-frequency mirrors for a real signal).

**Caution:** Real noise is often broadband and random, not a single clean 430 Hz sine wave. Real wireless carriers are typically at much higher frequencies; these low frequencies are deliberately chosen for easy visualization.

## 3. What filtering and inverse transform actually do

The simplified workflow is:

```text
Received samples
    -> FFT
    -> inspect complex frequency bins
    -> apply a frequency-domain filter
    -> IFFT
    -> filtered time-domain samples
```

If we retain only the 50 Hz component in the ideal example, we obtain approximately:

```text
y(t) = cos(2*pi*50*t)
```

The **IFFT is already the reconstruction operation**. There is no need to apply Fourier series between FFT and IFFT.

Filtering means multiplying the complex spectrum `X[k]` by a frequency response `H[k]`:

```text
Y[k] = H[k] * X[k]
y[n] = IFFT(Y[k])
```

A filter generally modifies the signal. The IFFT reconstructs the **modified** signal, not necessarily the original received signal or the transmitted data.

## 4. Fourier series versus Fourier transform

**Fourier series:** For a periodic signal with fundamental frequency `f0`, components occur at integer multiples `0, f0, 2*f0, ...` and their negative counterparts. The coefficients tell us the weight and phase of each harmonic. Reconstruction is a **sum**.

```text
x(t) = sum over integers k of c[k] * exp(j*2*pi*k*f0*t)
```

**Fourier transform:** For a general nonperiodic signal, the frequency variable is continuous, and reconstruction uses an **integral**.

```text
X(f) = integral x(t)*exp(-j*2*pi*f*t) dt
x(t) = integral X(f)*exp(+j*2*pi*f*t) df
```

Both integrals extend from negative infinity to positive infinity when defined in the usual sense. Some ideal periodic signals require generalized functions (Dirac impulses) rather than ordinary integrable transforms.

**DFT / FFT:** A sampled, finite-length signal is represented by a discrete set of complex frequency bins. The FFT is an efficient algorithm for computing the DFT; the IFFT computes the inverse DFT. This is the practical digital version often used in software and communications.

## 5. Why complex numbers matter

Frequency alone cannot reconstruct a waveform. Compare:

```text
x(t) = cos(2*pi*50*t)
y(t) = sin(2*pi*50*t)
```

Both have 50 Hz frequency and amplitude 1, but different phase. A frequency representation must retain **phase**, not merely a list of peak frequencies.

A complex coefficient has real and imaginary parts:

```text
C = a + j*b
magnitude = sqrt(a*a + b*b)
phase = atan2(b, a)
```

Euler's identity gives the compact language:

```text
exp(j*theta) = cos(theta) + j*sin(theta)
```

For example:

```text
cos(2*pi*f*t) = 0.5*exp(j*2*pi*f*t)
                + 0.5*exp(-j*2*pi*f*t)
```

The two complex rotations combine to produce a real signal. For real-valued input samples, the DFT has conjugate symmetry: `X[N-k] = conjugate(X[k])` (indices modulo `N`).

**Are real numbers insufficient?** Not in an absolute mathematical sense. You can use separate real sine and cosine coefficients. Complex numbers are preferred because they package these two coordinates neatly, simplify phase shifts and filtering, and make many derivations and algorithms cleaner. In wireless systems, complex **I/Q (in-phase/quadrature)** samples also conveniently represent amplitude and phase of a modulated carrier.

## 6. A runnable Python example

Requires `numpy` and `matplotlib`. Save the code below as `fourier_demo.py` and run it with Python. It uses a one-second recording at 2,000 samples per second, so 50, 120, and 430 Hz land exactly on FFT bins. That is a deliberately convenient case.

```python
import numpy as np
import matplotlib.pyplot as plt

fs = 2000                  # samples per second
N = 2000                   # one second
n = np.arange(N)
t = n / fs

wanted = np.cos(2 * np.pi * 50 * t)
interference = 0.55 * np.cos(2 * np.pi * 120 * t + 0.7)
noise_tone = 0.12 * np.sin(2 * np.pi * 430 * t)
received = wanted + interference + noise_tone

# Real-input FFT: only the nonnegative-frequency bins are stored.
X = np.fft.rfft(received)
freqs = np.fft.rfftfreq(N, d=1 / fs)

# Toy ideal frequency selection: keep the 50 Hz bin only.
# For a real signal, irfft reconstructs the conjugate negative-frequency half.
Y = np.zeros_like(X)
Y[np.isclose(freqs, 50)] = X[np.isclose(freqs, 50)]
recovered = np.fft.irfft(Y, n=N)

print('Max reconstruction error:', np.max(np.abs(recovered - wanted)))

fig, axes = plt.subplots(3, 1, figsize=(10, 8))
axes[0].plot(t[:200], received[:200], label='Received')
axes[0].plot(t[:200], wanted[:200], '--', label='Desired')
axes[0].set_title('Time domain: first 100 ms')
axes[0].legend()

# Divide by N for a useful amplitude scale on this one-sided plot.
amplitude = 2 * np.abs(X) / N
axes[1].plot(freqs, amplitude)
axes[1].set_xlim(0, 500)
axes[1].set_title('One-sided FFT magnitude')
axes[1].set_xlabel('Frequency (Hz)')

axes[2].plot(t[:200], recovered[:200], label='After FFT filter + IFFT')
axes[2].plot(t[:200], wanted[:200], '--', label='Desired')
axes[2].set_title('Reconstructed time-domain signal')
axes[2].legend()
plt.tight_layout()
plt.show()
```

**Expected observation:** Peaks near 50, 120, and 430 Hz; the reconstructed signal matches the desired 50 Hz cosine to floating-point precision in this specially chosen example.

## 7. What FFT and IFFT do NOT solve by themselves

| Real-world challenge                | Why FFT/IFFT alone is not enough                                          | Typical next technique                                                                                   |
| ----------------------------------- | ------------------------------------------------------------------------- | -------------------------------------------------------------------------------------------------------- |
| Overlapping noise and wanted signal | Both occupy the same frequencies                                          | Matched filtering, coding, estimation, diversity, adaptive filtering                                     |
| Unknown wanted frequency/band       | A spectrum cannot label which peak is the message                         | Carrier detection, pilots, known preambles, spectrum allocation knowledge                                |
| Spectral leakage                    | A finite recording may not contain an integer number of cycles            | Window functions (Hann, etc.), longer observations, careful bin interpretation                           |
| Limited frequency resolution        | FFT bin spacing is `fs/N`                                                 | Observe longer; zero-padding smooths plots but does not improve true resolving power                     |
| Aliasing                            | Frequencies above Nyquist can fold into lower frequencies during sampling | Analog anti-alias filter; sample above twice the highest relevant bandwidth (with practical guard bands) |
| Time-varying signals                | One FFT loses information about when events occurred                      | Short-time Fourier transform (STFT), spectrograms                                                        |
| Phase/timing mismatch               | Correct frequencies do not guarantee correct symbol timing                | Timing recovery, carrier-frequency-offset correction, phase synchronization                              |
| Multipath fading                    | Reflections distort amplitudes and phases across frequencies              | Channel estimation, equalization, diversity, OFDM cyclic prefix                                          |
| Recovering transmitted bits         | An IFFT gives samples, not decoded information                            | Demodulation, symbol decisions, error-correcting decoding, framing                                       |
| Filtering in blocks                 | Hard cuts in FFT bins and block boundaries can cause ringing/artifacts    | Designed FIR/IIR filters, overlap-add/overlap-save, windowing                                            |
| Real-time operation                 | Processing must meet latency, memory, and computational budgets           | Streaming buffers, efficient FFT sizes, hardware/DSP optimization                                        |

### A closer look at three limitations

#### A. FFT resolution

With `fs = 2000 Hz` and `N = 2000`, bin spacing is `2000/2000 = 1 Hz`. If you only collect `N = 200` samples, spacing becomes `10 Hz`. Two close tones may be hard to distinguish. Zero-padding creates more plotted points but cannot recover information absent from the short observation.

#### B. Leakage

Our 50 Hz tone fits exactly 50 cycles in one second. Try changing it to 50.5 Hz while retaining a one-second rectangular observation: energy spreads across neighboring bins. A Hann window can reduce sidelobes but changes peak shapes and requires amplitude calibration.

#### C. Shared-frequency noise

Suppose the desired 50 Hz cosine is mixed with another 50 Hz cosine of unknown phase. Both land at the same spectral location. Removing the entire 50 Hz bin would also remove the desired signal. Fourier analysis alone cannot uniquely separate them.

## 8. What a real wireless receiver still needs

A more realistic conceptual pipeline is:

1. **Antenna and RF front end:** Select an RF band, amplify weak signals, suppress out-of-band interference.
2. **Downconversion and I/Q sampling:** Represent the chosen band as complex baseband samples; apply anti-alias filtering and analog-to-digital conversion.
3. **Detection and synchronization:** Locate the transmission, correct carrier-frequency/phase offsets, and recover timing.
4. **Channel estimation and equalization:** Compensate for fading and multipath.
5. **Frequency-domain processing where appropriate:** FFT in OFDM receivers; equalization or subcarrier processing. Not every receiver needs an FFT-based filter.
6. **Demodulation:** Convert signal points or waveforms into symbol/bit likelihoods.
7. **Error-correction decoding and framing:** Recover reliable user data and validate packets.

**OFDM example:** An OFDM transmitter maps data symbols to frequency-domain subcarriers and commonly uses an **IFFT** to generate time-domain samples. The receiver commonly uses an **FFT** to recover subcarrier values. The receiver must still synchronize, estimate/equalize the channel, demap symbols, and decode bits. This is an important example where FFT/IFFT are central but not sufficient.

## 9. Mini experiments for the learner

1. Change `50` to `80` in both the desired signal and the bin selector. What changes in the time plot and spectrum?
2. Keep the desired signal at 50 Hz but select 120 Hz instead. What does the IFFT reconstruct?
3. Change the phase `0.7` of the 120 Hz tone to `1.5`. Does its peak move? Does its time waveform change?
4. Change `N` to `200` while keeping `fs = 2000`. What happens to bin spacing?
5. Change 50 Hz to 50.5 Hz and examine spectral leakage. Why is selecting only one bin no longer reliable?
6. Add random noise with `0.2 * rng.standard_normal(N)` where `rng = np.random.default_rng(42)`. Why is the spectrum no longer just a few lines?

## 10. Quick comprehension check

**Q: If I already know the frequencies, can I add sinusoids manually?**  
Yes, if you also know the correct amplitudes and phases. The inverse transform formalizes this reconstruction, especially for many components.

**Q: Do I run Fourier Series after an FFT filter?**  
No. Use the IFFT to reconstruct the filtered discrete-time samples.

**Q: Does an FFT remove noise?**  
No. It changes representation. A designed filter or other estimation method does the noise/interference suppression.

**Q: Is the output of an IFFT always the original signal?**  
Only if you preserve the full appropriate spectrum and apply a matching inverse transform. Modifying bins changes the output.

**Q: Why is the spectrum complex if my microphone samples are real?**  
Because complex coefficients encode sine/cosine contributions, including phase. Their conjugate symmetry ensures real reconstruction.

## 11. Final mental model

Think of a signal as a recipe:

- **Fourier series:** A recipe with discrete harmonic ingredients for a repeating signal.
- **Fourier transform:** A frequency-based recipe for a general signal.
- **Complex coefficients:** How much of each ingredient and how it is aligned.
- **Filter:** Edit the recipe.
- **Inverse transform:** Cook the edited recipe back into a time waveform.
- **Receiver engineering:** Decide which ingredients carry the message, correct channel effects, and decode the actual information.

The crucial distinction: **recovering a cleaner waveform is not the same as recovering the transmitted message.**

---

_Educational note: The signal examples are synthetic and simplified for teaching. The PowerPoint companion uses illustrative graphs, not measurements from an actual wireless receiver._

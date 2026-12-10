# 25 Nov 2026 — overview of machine learning in the pulsar navigation chain (literature only; no code or docs change)

Jasper: "I am supervising this AI engineering master's student as a side project related to pulsar navigation;
she's investigating the potential applications of machine learning in the entire processing chain. Can you provide
an overview for me?" And during planning: "this is for her project, not mine. I am just asking it in the context of
this project as a lot of context for her is also the same as here".

So the overview is for the student's project. It proposes nothing for PulsarSimMatlab: no roadmap item, no open
item in the notes, no change to any stage. No repository code, docs or notes were changed. Nothing was run in
MATLAB. Nothing is committed.

## Jasper's choices (asked before the work)

- Sources: literature-checked, in this session, no researcher fan-out.
- Form: one Markdown file in `reports/`.
- Audience: Jasper as supervisor, ending in ranked topics.

## Where the file is

`reports/Machine learning in the pulsar navigation chain.md` (about 4,200 words with its source list; `reports/` is git-ignored, so the
file is on this Mac only). Eight sections: summary, the frame, stage by stage, training data, ranked topics, what to
avoid, questions to settle with her, sources.

## How it was made

- Read first: docs index, pipeline, excision, detection, limits and receiver pages; the notes' stage list. The
  project had no mention of machine learning anywhere.
- Eleven web searches (standard mode), then two fetch agents that opened 25 pages to confirm title, authors, year
  and the one claim used. This is ordinary page reading, not a researcher fan-out.
- 21 papers confirmed on their abstract pages; 4 could not be opened or found and are listed as such in Section 8
  of the report; nothing in the text rests on those alone. No paper was read in full.

## What kind of statements these are

- Paper claims: from abstract pages, through a fetch tool that summarises; quoted phrases are paraphrase-level.
- Project numbers in the report (−38 dB, −44 dB, ~8,000 pulses, 0.95 ± 0.08, SNR 11.5 per pass, 72.5 GB/s, 0.05 s)
  were read from the docs pages of 24 Nov and are marked "this project". They illustrate the regime; they are not
  claims about the student's receiver, which I do not know.
- The verdicts per stage and the ranking of topics are my own judgement, not a paper's.

## The conclusion in short

- For a known pulsar in Gaussian noise the classical chain is already optimal; ML can only win where the model is
  wrong (interference, changing pulse shape, clock, hardware), and must keep the TOA error bar honest.
- No published work was found on ML for radio pulsar navigation with a small ground receiver.
- Ranked topics: (1) learned RFI flagging judged by the TOA, (2) simulation-based inference of the TOA and its
  error bar, (3) mode recognition (depends on her receiver's signal-to-noise), (4) clock prediction against a
  Kalman filter, (5) a network on the FPGA, only with hardware.
- Not recommended: candidate classification on HTRU2, voltages-to-TOA in one network, learned dedispersion, a
  neural surrogate of the simulator.

## Open

- Jasper has not yet read the report.
- Not searched: ML for array calibration, for the ionosphere, and for the whole-turn ambiguity search.
- The report lists five questions to settle with the student (data, receiver, hardware, kind of ML, duration).

## 30 Nov 2026: reinforcement learning for interference, and four papers from the student (discussion only)

Jasper: "I have been exploring the idea of reinforcement learning for minimizing the interference in frames, for an
alternative to traditional detection", then four papers the student sent him
(`…/PulsarNavigationPapers /Reinforcement_Learning_Papers/`, outside the repository), then "How is RL related to
CMA-ES optimisation?". No file in the repository changed except this note. The report was not changed.

Read in full (text extracted with the Mac's PDFKit into the session scratchpad; figures not seen):

- Oakes, Ralph & Barr (AMOS 2024), RL for tasking a ground sensor on LEO satellites. Own conclusion: "no significant
  difference between the non-myopic and greedy policies".
- Puangragsa et al., Galaxies 13, 137 (2025), recurrent RL (PPO + LSTM) steering a 12 m dish away from aircraft and
  satellites. Median coverage 521 deg²/h against 454 for a proportional controller that ignores the interference;
  18 million steps, over 200 h; no convergence without supervised pre-training. Avoidance by pointing, not excision.
- Lee et al., Advances in Astronomy 2021, HTRU2 candidate classification with resampling. Not RL. The headline
  accuracy 0.993 is with resampling before the train/test split; split first, their Table 13 gives 0.981, F1 0.892.
  Read: opening, method of splitting, Table 13, conclusion; not the whole paper.
- Kamble et al., AIP Conf. Proc. 3227, 050012 (2025), a general RL overview. Weak: it calls Sarsa model-based and
  describes a "novel" drone method with no data.

Three web searches (results only, pages not opened): Kirk, Rau & Ramyaa 2024 (arXiv:2410.17135, Q-learning for
calibration and flagging in interferometry); Yatawatta, Boonstra & Broekema (arXiv:2412.14775, RL picks numerical
precision in an online flagger); Yatawatta & Avruch 2021 (arXiv:2102.03200, RL tunes a calibration hyperparameter).

My assessment, given to Jasper: none of the four replaces detection with RL. Flagging a frame does not change the
next frame, so it is a classification problem (labels exist in a simulator), at most a bandit. RL fits one level up:
choosing how a classical detector is run per channel and block, scored by a pulsar-free quality measure. A reward
taken from the pulse biases the TOA. For a few fixed settings CMA-ES is the simpler tool; RL or a bandit only when
the best setting depends on the context. Own arithmetic, this project's fixed panel: 6.4·10¹⁰ samples per 120 s
sub-int against one reward; a 1 % gain in a pass's SNR of 11.5 needs about 680 passes to show at 3σ.
The CMA-ES statements (Salimans et al. 2017; natural evolution strategies) are from memory, not checked.

## 1 Dec 2026: the RL section added to the report

Jasper, on the action: "Blank or keep it". Then: "asking one more, are you aware the pipeline should not change due
to this conversation?" (yes: nothing in functions, tests, scripts or docs was touched, and nothing is proposed for
them), and "okay. Add the RL section to the report".

- `reports/Machine learning in the pulsar navigation chain.md` has a new Section 4, "Reinforcement learning: where
  it fits" (4.1 what the literature does with it; 4.2 blank or keep, three cases; 4.3 why this action weakens the
  case for RL; 4.4 RL and CMA-ES; 4.5 a four-arm experiment). The old Sections 4 to 8 are now 5 to 9, with their
  cross-references. Also: a paragraph in the summary, one sentence under ranked topic 1, one bullet under "What to
  avoid", references [23] to [31]. Nine sections, about 5,900 words with the source list. The version before the
  change is in the session scratchpad only (`ml_report_before_rl.md`).
- Checked before writing: six abstract pages through one fetch agent. Confirmed: Yatawatta & Avruch 2021, Salimans
  et al. 2017, Hansen 2016 (CMA-ES tutorial), Wierstra et al. 2011.
- **Two statements of 30 Nov did not hold up and are corrected in the report.** I had told Jasper that in three
  papers "RL tunes or schedules around a classical detector". For Yatawatta, Boonstra & Broekema (arXiv:2412.14775)
  the abstract has no RL at all (energy and polarization statistics); the RL claim came from a search summary. For
  Kirk, Rau & Ramyaa (arXiv:2410.17135, AJ 169, 43) the abstract describes a calibration workflow and names neither
  Q-learning nor interference flagging. The first is left out of the text; the second is cited for what its
  abstract says.
- Still from memory: that CMA-ES itself can be read as a natural-gradient step.

## 2 Dec 2026: summaries of the four papers, and the idea of a learned prior (discussion only)

Jasper asked for a summary of the four papers (given in chat; for Lee et al. also Table 8: with no resampling at
all, accuracy 0.980 and F1 0.887, so the properly measured gain of their method is close to nothing). Then: "so RL
is not really an application for RFI mitigation. What about a setup to learn the RFI spectrograms, and improving
excision by having a learned prior?" The report was not changed for this; nothing in the repository changed
except this note.

Two searches, then five abstract pages confirmed through one fetch agent:
Leeney, Handley & de Lera Acedo, Phys. Rev. D 108, 062006 (2023), arXiv:2211.15448 (a piecewise likelihood with a
Bernoulli prior on corruption); Anstey & Leeney 2023, arXiv:2310.02146 (the flagging threshold fitted as a free
parameter); Sihlangu, Oozeer & Bassett 2020, arXiv:2008.08877 (MeerKAT: the prior probability of RFI against
frequency, direction, baseline and time, from about 1500 h of flagged data); Ducharme et al. 2026, arXiv:2609.26904
(MWA: a posterior probability of RFI per time sample); Jayashankar et al. 2023, arXiv:2306.14411 (diffusion priors
per source for separating communication signals; no radio astronomy).

My assessment, given to Jasper (reasoning, not tested): a better fit than RL. The clean data's statistics are known
exactly here, so the interference is the only side left to learn. A prior moves the threshold; it changes nothing
for strong interference and matters for weak, structured interference. Form: a slow learned prior (which channel,
when, what period) that sets the thresholds of the fast classical detector, used to blank and not to subtract.
Risks: a prior learned from its own flags can run away (this project's periodic mask did, about 30 % blanked); the
false-flag budget; a prior is tied to its site. First step: the gap between a threshold mask and an oracle mask in
a simulator, in sensitivity and in bias. Own arithmetic: a 1 µs pulse in a 1 ms × 3.125 MHz spectrogram cell needs
about +20 dB to show at 5σ, against about +11 dB for one sample at full rate.

**Added to the report the same day** (Jasper: "Yes, add it"): a new Section 5, "A learned prior for interference"
(5.1 why a prior; 5.2 what it can and cannot do; 5.3 two timescales, and blank instead of subtract; 5.4 what exists;
5.5 risks; 5.6 the oracle gap first, and a fifth arm E with the oracle O as ceiling). The old Sections 5 to 9 are
now 6 to 10, with their cross-references. Also: a paragraph in the summary, a sentence at the end of 4.5 and under
ranked topic 1, references [32] to [36]. Ten sections, about 7,000 words with the source list. Checked after the
edit: headings 1 to 10 in order, every "Section n" points at the right heading, citations [1] to [36] all used.
The version before this change is in the session scratchpad only (`ml_report_before_prior.md`).
**A second search the same day** (Jasper: "are there any papers in the direction we are proposing now?"). Five
searches, ten pages through one fetch agent, one PDF read from its first page. The answer is yes for the core idea:
Jeffs, Lazarte & Fisher, Radio Science 41 (2006), doi:10.1029/2005RS003400: a Kalman tracker of a radar's aircraft
echoes at Green Bank predicts the next echoes, the prediction is a prior, and likely regions get "a lower detection
threshold". Dong's BYU thesis (2004) is the same line. So the two-timescale form has a precedent of twenty years,
with a hand-built prior for one radar. Not found: a prior learned from the data, for interference in general,
judged by the arrival time. Section 5.4 of the report was rewritten around this without being asked again (the
earlier text said I had found nothing, which the second search made misleading); references [37] to [44] added,
also Maan et al. 2021 (RFIClean), Morello et al. 2021 (IQRM), Hamid et al. 2022 (PSRFINET), Hellbourg et al. 2012,
Hellbourg & Morrison 2020, Gong et al. 2026 (MARS). Not confirmed and left out: Ellingson & Hampson 2003 (the link
led to another paper) and a "factor of two" timing gain from outlier flagging at UTMOST (search summary only).
The report is now about 7,700 words.

Project numbers used in Section 5, all from the docs: the one-sample threshold 13.82 (excision page), about 30 %
blanked by the periodic mask and 0.39 % / 3.4 % in the TOA error bar (index page).

## 9 Dec 2026: further ideas for the interference topic (discussion only)

Jasper: "back to the AI-in-RFI problem of the student: do you remember where we were?" (recap given from this
file), then "more ideas to investigate for the student?". No search today; every idea below is my own reasoning
and I have not checked whether papers exist for it. The report was not changed; nothing in the repository changed
except this note.

Ideas given, all inside the frame of Sections 4.5 and 5.6 of the report (oracle gap first, scored by the TOA and
its error bar):

- A. Posterior weights instead of a hard mask: prior × likelihood gives a probability per cell, used as the weight
  in the fold. One more arm next to E. Risk: a weight between 0 and 1 lets interference through, so bias.
- B. The outputs together (two polarisations, two beams): interference is usually polarised and common to both
  beams. Classical covariance test first, learned combination second. The noise shared between beams formed from
  the same elements must be in the null. Only if her data has more than one output.
- C. A flagger with a stated false-flag rate on real, unlabelled data: train on the simulator, calibrate on site
  against the exactly known clean statistics (conformal prediction is the ML name).
- D. How many minutes at a new site before a learned prior beats the plain threshold (few-shot / meta-learning
  across simulated sites).
- E. Recognising what the interferer is (signal classification), as input to the prior and to an automatic site
  survey. Must be tied to the TOA through the choice of mitigation.
- F. A generative model of recorded interference to feed the simulator (not the surrogate of the whole simulator
  that Section 8 advises against). Needs real recordings.
- Lower: a learned detector for noise-like digital broadcast (hidden periodicity). Steady noise-like interference
  mostly raises the noise floor, so blanking gains little.

My pick, given to Jasper: A first, then C; B if she has several outputs. Still not searched, as on 25 Nov: ML for
array calibration, for the ionosphere, and for the whole-turn ambiguity search.

### Same day: the learned prior in more depth (discussion only)

Jasper: "any more in-depth on the learned prior?". Read first: Sections 4.2 to 5.6 of the report and the excision
docs page (thresholds 13.82 … 2.69, guard of 10 samples, windows of 1 to 16). No search, nothing run; all numbers
below are my own arithmetic by hand, with this project's 4.17 MHz channel rate as the example.

- **A lowered threshold buys little.** For one sample the threshold is ln(1/PFA), so prior odds move it only
  logarithmically. All of a 10⁻⁶ false-flag budget put into a fraction f of the cells: f = 1 → 13.82 (11.4 dB),
  10⁻² → 9.21 (9.6 dB), 10⁻⁴ → 4.61 (6.6 dB). A very sharp prior gains about 5 dB.
- **So the value is at the other end: blank on prediction alone.** The task becomes forecasting an emitter's
  timing (capture fraction against blanked fraction), not learning spectrogram images. Section 5.3 of the report
  leans on the lowered threshold; this shifts the weight.
- **Lowered thresholds also truncate the noise:** at 4.61 the kept noise has a mean 4.6 % low in those cells;
  blanking on prediction does not select on the data.
- **Training without runaway:** learn the emitter's clock from detections at the unshifted threshold only; the
  weak pulses share that clock. **Check without labels and without the pulsar:** stack the power at the predicted
  times; an excess s over N samples shows at s·√N (s = 0.1 over 8·10⁴ samples: 28σ). Blank only what the stack
  confirms.
- **Where weak pulses hurt:** excess variance in a channel's fold ≈ R·(s·w)²/fs for R pulses a second of w
  samples at s × the baseline, arrival phases taken as random against the pulsar. 2 µs pulses at 2.5 × the
  baseline, 1000 a second: about 10 %. 100 µs pulses at 0.5 ×, 300 a second: about 3 times the noise variance,
  and no window of 1 to 16 samples flags them. Per channel; a narrow radar hits one or two of 128. A regular
  period gives less than this, a period near a multiple of the pulsar's gives a false feature instead.
- **What "learned" adds to Jeffs et al.:** an unknown number of unknown emitters at an unknown site. Sorting
  detected pulses by emitter is "deinterleaving" in the radar-warning literature (from memory, not checked).

Not checked: the variance formula against a simulation; whether the fold's weights here would absorb such shot
noise (they would only if they came from the measured scatter).

### Same day: papers on the Bayesian side (search; report not changed)

Jasper: "papers on the bayesian estimation?". Eleven web searches (standard mode), then one fetch agent on 15
pages. Already in the report and not searched again: Leeney et al. 2023 [33], Anstey & Leeney 2023 [34], Ducharme
et al. 2026 [35], Sihlangu et al. 2020 [32], Jeffs et al. 2006 [37].

Confirmed on the abstract page (title, authors, year, and the claim):
- Vallisneri & van Haasteren, arXiv:1609.02144 (DOI 10.1093/mnras/stx069): Bayesian pulsar timing with an outlier
  probability per TOA, inferred together with the timing and noise parameters.
- Adams & MacKay, arXiv:0710.3742: online posterior of the run length since the last changepoint.
- Mottier, Chardon & Pascal, arXiv:2312.11178: unsupervised radar deinterleaving, unknown number of emitters,
  clustering + optimal transport. Not Bayesian.
- Gunn, Hosford, Mannion et al., arXiv:2503.13476: transformer metric learning for deinterleaving, unknown number
  of emitters. Not Bayesian.

Confirmed in part:
- Bao, Li, Zhu & Wang, arXiv:2302.04407: Bayesian non-parametric HMM, streaming, for a multi-function radar's
  work modes; the model infers the number of states. The abstract names neither missing pulses nor a Dirichlet
  process (the search summary had both).
- Gregory & Loredo 1992 (ApJ, bibcode 1992ApJ...398..146G): constant model against periodic models by Bayesian
  comparison. Read on a secondary page (ADS did not load); the Occam penalty is from the search summary only.
- Agnihotri & Kaur, arXiv:2609.25057: metric learning for "open-world" de-interleaving; the abstract does not
  define open-world.
- Hogg, Bovy & Lang, arXiv:1008.4686: the abstract confirms bad data and a generative model; that it recommends a
  mixture with a probability of badness per point is from secondary pages in the search, not the abstract.
- Finlay, Bassett, Kunz & Oozeer, arXiv:2502.00106 (A&A 701, A286): trajectory-based subtraction of satellite
  interference; the abstract does not say Bayesian.

Not confirmed (pages behind a login or a certificate error; search summaries only, which were wrong twice on
30 Nov, so not to be cited as they stand):
- Willett, Niu & Bar-Shalom, "Integration of Bayes detection with target tracking", IEEE Trans. Signal Process.
  49(1), 17–29 (2001), DOI 10.1109/78.890334: a tracker's prediction as prior, the threshold lowered near the
  predicted measurement and raised elsewhere. If it holds, the closest statement of the report's Section 5.
- Zhidkov, on the optimal blanking threshold for impulsive noise in OFDM receivers (Bernoulli-Gaussian model, the
  threshold depends on the impulse probability). Exact reference not obtained.
- Two track-before-detect papers in EURASIP J. Adv. Signal Process. (DOI 10.1155/2008/428036 and
  10.1186/1687-6180-2013-45).

Dropped: arXiv:2512.01288 (the abstract says nothing about interference; the search summary did) and
arXiv:2604.26890 (21 cm foreground separation).

Not found: a per-sample Bayesian interference posterior applied to pulsar timing at voltage level; one paper with
Bayesian deinterleaving, an unknown number of emitters and missing pulses together. No paper was read in full.

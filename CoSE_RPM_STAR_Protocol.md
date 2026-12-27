# Protocol for simulated microgravity multi-omics and phenomics using the CoSE SciSpinner MAX Random Positioning Machine with integrated NASA OSDR metadata capture

**Authors:** Richard J. Barker¹\* (ORCID: `0000-0001-5681-9857`) *[Add co-authors and affiliations]*  
¹Purdue University / Collaborative Science Environment (CoSE), West Lafayette, IN, USA  
\*Correspondence: *[Insert corresponding email]*

---

## Summary

Ground-based microgravity analogues are essential for dissecting gravity-sensing mechanisms and preparing biological payloads for spaceflight. Here, we present a standardized protocol for operating the Collaborative Science Environment (CoSE) **SciSpinner MAX**—an open-architecture, deterministic dual-axis Random Positioning Machine (RPM) / 3D clinostat—to perform reproducible simulated microgravity experiments for plant seedlings (*Arabidopsis thaliana*) and adherent cell cultures. We detail hardware setup, 9-axis Inertial Measurement Unit (IMU) zero-*g* calibration, asynchronous axis configuration (`scispinner-config.json`), 12 MP/850 nm IR time-lapse imaging, rapid sample harvesting for transcriptomics (RNA-seq), and continuous capture of **NASA Open Science Data Repository (OSDR)** ISA-Tab metadata (`i_investigation.txt`, `s_study.txt`, `a_assay.txt`). Integrating OSDR/ISSOP metadata collection directly into benchtop workflows ensures FAIR compliance and cross-study comparability with International Space Station (ISS) datasets.

**Subject areas:** Plant Sciences; Cell Biology; Systems Biology; Omics; Biotechnology; Aerospace Engineering

---

## Graphical abstract

> **[Placeholder for Graphical Abstract]**  
> *Suggested 4-panel schematic:* (1) Pre-run OSDR Investigation/Study metadata & `scispinner-config.json` setup → (2) CoSE SciSpinner MAX incubator mounting & 9-axis IMU zero-*g* calibration → (3) Asynchronous dual-axis rotation ($\langle g \rangle \le 10^{-3}\ g$) with 850 nm IR time-lapse & 1 Hz environmental logging → (4) Rapid (<2 min) snap-freezing for RNA-seq, SOAPP/ImageJ morphometrics, and NASA OSDR BDME submission.

---

## Highlights

- Standardized workflow for the CoSE SciSpinner MAX deterministic dual-axis RPM
Onboard 9-axis IMU zero-*g* calibration verifies time-averaged residual gravity ($\langle g \rangle \le 10^{-3}\ g$)
- In-core **RGBW LED halo** maintains a stationary directional light vector in the plant's reference frame during 3D rotation
- **850 nm IR LED** + **12 MP core camera** enable photoreceptor-silent dark kinematics ($\theta(t)$, circumnutation)
- Integrated capture of **NASA OSDR** GeneLab (RNA-seq) and ALSDA (kinetic phenomics) ISA-Tab metadata (`osdr_metadata_checklist.csv`)

---

## Before you begin

Simulated microgravity devices—such as 2D/3D clinostats and Random Positioning Machines (RPMs)—are widely used on Earth to nullify the directional gravity vector and induce cellular and transcriptional responses comparable to true spaceflight. However, cross-study reproducibility is often limited by unverified residual acceleration, inconsistent rotational profiles, shear stress from air bubbles, and incomplete metadata reporting. The CoSE **SciSpinner MAX** addresses these gaps by combining independent closed-loop geared stepper motors (0.05–5 rpm per axis, settable to 0.001 rpm), a detachable 9-axis Inertial Measurement Unit (IMU) mounted at the sample position to empirically measure time-averaged gravity ($\langle g \rangle$), and 1 Hz temperature/humidity logging. Crucially for **plant tropism research**, the SciSpinner MAX core houses an **RGBW LED halo**, an **850 nm infrared (IR) LED halo**, and an integrated **12 MP core time-lapse camera** that rotate *with* the sample. Unlike external incubator lighting—which is scrambled by 3D rotation—the in-core RGBW halo delivers a **stationary directional light vector in the plant's own reference frame** while gravity is nullified, enabling spectral dissection (R/G/B/W) of phototropism and photoreceptor-silent 850 nm IR dark kinematics ($\theta(t)$, circumnutation, and loss of $1g$ memory) to unmask secondary tropisms such as hydrotropism and chemotropism.

This protocol is structured around **plant seedling multi-omics and root phenomics** (*Arabidopsis thaliana* on solid agar plates) as the primary workflow, with an **optional module for adherent mammalian cell cultures** in bubble-free flasks. Throughout every step, we integrate **International Standards for Space Omics Processing (ISSOP)** and **NASA Open Science Data Repository (OSDR)** ISA-Tab metadata capture (see [osdr_metadata_checklist.csv](file:///Users/drb_laptop/Documents/RPM_omics/osdr_metadata_checklist.csv)) so that raw FASTQ files, IMU logs, environmental telemetry, and phenomic measurements are immediately ready for submission via the OSDR Biological Data Management Environment (BDME).

> **Note:** While this protocol targets the **SciSpinner MAX** (dual-axis, 167 mm sample chamber, ≤1 kg balanced load), single-axis teaching or preliminary assays can be adapted to the **SciSpinner Duo** by using single-axis rotation parameters and omitting outer-frame configuration fields.

### Institutional permissions

All experiments involving genetically modified organisms (GMOs, e.g., *Arabidopsis* mutant lines or viral-transduced human cell lines), plant quarantine materials, or biological agents must be performed in accordance with relevant institutional biosafety committee (IBC) and national guidelines. Obtain required approvals before initiating cultures.

---

### Initialize OSDR Investigation and Study metadata

**Timing:** 20 min

To prevent metadata loss at publication or submission, initialize your NASA OSDR ISA-Tab records (`i_investigation.txt` and `s_study.txt`) before preparing biological samples.

1. Assign a unique **Investigation Identifier** (e.g., local lab ID prior to OSDR `OSD-XXX` assignment) and record:
   a. **Investigation Title & Description:** Summarize biological question, simulator hardware (CoSE SciSpinner MAX), and assays (e.g., RNA-seq + root morphometrics).
   b. **Personnel & Roles:** Principal Investigator, Experiment Lead, and Data Submitter names, institutional affiliations, emails, and ORCIDs (e.g., `0000-0001-5681-9857`).
2. Pre-populate **Study Design Descriptors** and **Characteristics** in `osdr_metadata_checklist.csv`:
   a. **Organism:** Scientific name and NCBI Taxonomy ID (e.g., *Arabidopsis thaliana*, `NCBITaxon:3702`; or *Homo sapiens*, `NCBITaxon:9606`).
   b. **Strain / Ecotype / Genotype:** e.g., `Col-0`, `d14-1 htl-3`, or `MCF 10A` with repository/stock IDs.
   c. **Study Factors:** Define experimental factor levels explicitly (e.g., `Gravity Condition`: `Simulated Microgravity (0g RPM)` vs. `1g Static Control`; `Light Regime`: `Darkness (0 μmol m⁻² s⁻¹)` vs. `White LED (10 μmol m⁻² s⁻¹)`; `Exposure Duration`: `48 h`).

---

### Prepare growth media, plates, and `scispinner-config.json`

**Timing:** 2–3 h (plus 2 days stratification for *Arabidopsis*)

1. **Prepare solid agar plates (Plant workflow):**
   a. Prepare 0.5× Murashige and Skoog (MS) medium—or **ammonium-free nutrient medium** if specifically assaying root phototropism—supplemented with 1% (w/v) agar (10 g/L) and 0.5% (w/v) sucrose (5 g/L).
   b. Autoclave at 121 °C for 20 min, cool to ~55 °C, and pour into sterile **10 × 10 cm square Petri dishes** (or **60 mm / 120 mm round Petri dishes** depending on the SciSpinner MAX sample holder insert).
   c. Allow plates to solidify in a laminar flow hood, seal in sleeves, and store at 4 °C for up to 2 weeks.
   > **CRITICAL:** If studying root phototropism under simulated microgravity, use ammonium-free medium because ammonium ions promote straight root growth and can confound phototropic bending assays.
2. **Surface-sterilize and sow seeds:**
   a. Surface-sterilize *Arabidopsis thaliana* seeds (e.g., weak bleach/ethanol solution for 10 min, followed by 4–5 sterile water rinses).
   b. Sow 10–12 seeds in a single horizontal line near the top edge of the agar plate (using a sterile pipette tip or Vacuum Seed Sowing Manifold) so roots can grow downward toward the center of rotation.
   c. Seal plate edges with breathable **Micropore tape** (avoid parafilm if gas exchange is required).
   d. Stratify plates wrapped in foil at 4 °C for 48 h to synchronize germination.
3. **Generate `scispinner-config.json` & calibrate in-core RGBW/IR optics:**
   a. Open the CoSE Web Interface and specify:
      - **Inner (core) axis speed** and **outer (frame) axis speed** within `0.05–5.000 rpm` (settable to `0.001 rpm` precision). Choose **non-integer, asynchronous ratios** (e.g., `1.370 rpm` inner / `0.830 rpm` outer) to prevent synchronous locking.
      - **In-core RGBW LED halo & 850 nm IR regime:** Program individual R, G, B, W channel PWM values (calibrated inside the core at the plate plane with a quantum PAR meter to e.g., `1` or `10 μmol m⁻² s⁻¹`), or set all RGBW channels to `0` with `ir_850nm_sync_with_camera: true` for photoreceptor-silent dark kinematics.
      - **Time-lapse camera interval:** Set `10 min` (5–15 min recommended) on the 12 MP core camera to resolve kinetic root curvature $\theta(t)$ and circumnutation.
   b. *Optional (Optical Baffling & Non-Light Tropisms):* Fit opaque 3D-printed sleeves over the root or shoot zone to decouple shoot-to-root light-piping from direct root-tip photoperception, or prepare split-agar plates (water-potential or $\text{NH}_4^+$/$\text{NO}_3^-$ gradients) to assay hydrotropism/nutritropism under 850 nm IR darkness.
   c. Export `scispinner-config.json` (see [scispinner_config_template.json](file:///Users/drb_laptop/Documents/RPM_omics/scispinner_config_template.json)) to a FAT32-formatted USB drive.

---

## Key resources table

*(Also provided as a machine-readable CSV at [key_resources_table.csv](file:///Users/drb_laptop/Documents/RPM_omics/key_resources_table.csv).)*

| REAGENT or RESOURCE | SOURCE | IDENTIFIER |
| :--- | :--- | :--- |
| **Experimental models: Organisms/strains** | | |
| *Arabidopsis thaliana* ecotype Col-0 | ABRC / Lab stock | NCBITaxon:3702; CS70000 |
| *Arabidopsis thaliana* mutant (e.g., *d14-1 htl-3*) | Lab stock | *[Insert stock ID]* |
| *Optional:* Human MCF 10A (GFP-KDEL / SUN1L-KDEL) | ATCC / Lab stock | NCBITaxon:9606; CRL-10317 |
| **Chemicals, media, and reagents** | | |
| Murashige & Skoog (MS) basal salts (or ammonium-free base) | PhytoTech Labs / Sigma | *[Insert Cat#]* |
| Agar (plant cell culture tested) | Sigma-Aldrich | *[Insert Cat#]* |
| Sucrose | Sigma-Aldrich | *[Insert Cat#]* |
| QIAzol Lysis Reagent / TRIzol | Qiagen / Thermo Fisher | Cat# 79306 |
| RNeasy Micro / Plant Mini Kit | Qiagen | Cat# 74004 / 74904 |
| *Optional (cell culture):* DMEM/F12 (no phenol red) | Gibco / Thermo Fisher | *[Insert Cat#]* |
| *Optional (cell culture):* 4% Paraformaldehyde in PBS | Thermo Fisher | *[Insert Cat#]* |
| **Critical commercial assays & sequencing** | | |
| TruSeq Stranded Total RNA / mRNA Library Prep | Illumina | *[Insert Cat#]* |
| **Hardware & instruments** | | |
| CoSE SciSpinner MAX (dual-axis RPM / 3D clinostat) | CoSE Instruments (`cosecloud.com`) | SciSpinner MAX |
| CoSE 9-axis IMU Motion Sensor Module | CoSE Instruments | Included with SciSpinner MAX |
| CoSE 12 MP Core Camera + 850 nm IR LED array | CoSE Instruments | Integrated |
| Standard growth chamber / CO₂ incubator ($\ge 500 \times 500 \times 500\text{ mm}$) | Various | Operating range: 15–40 °C, 20–95% RH |
| Quantum / PAR Light Meter | LI-COR / Apogee | *[Insert Model]* |
| **Software and algorithms** | | |
| CoSE Web Interface & Firmware | CoSE Instruments | `cosecloud.com` |
| ImageJ / Fiji | NIH | https://imagej.net/software/fiji/ |
| SOAPP (Simple Online Automated Plant Phenomics) | Barker Lab (`10.2478/gsr-2026-0008`) | GitHub / Web |
| NASA GeneLab RNA-seq Consensus Pipeline | NASA OSDR (`10.1016/j.isci.2021.102361`) | https://osdr.nasa.gov/ |
| TOAST (Test of Arabidopsis Space Transcriptome) | Barker et al. (`10.3389/fpls.2020.00147`) | https://github.com/dr-richard-barker/ |
| **Other** | | |
| Square Petri dishes (10 × 10 cm, non-vented) or 60/120 mm dishes | Fisher / VWR | *[Insert Cat#]* |
| 3M Micropore surgical tape | 3M | Cat# 1530-1 |
| *Optional (cell culture):* Chamber flasks on slides / T25 flasks | Thermo Fisher | Cat# 170920 (or T25) |

---

## Materials and equipment

### Reagents and media

- **Plant Growth Medium (0.5× MS or Ammonium-Free Agar):** Dissolve basal salts and 5 g/L sucrose (0.5% w/v) in Type 1 ultrapure water, adjust pH to 5.7–5.8 with KOH, add 10 g/L agar (1% w/v), and autoclave. Store poured plates at 4 °C for up to 2 weeks.
- **RNA Extraction & Preservation:** Liquid nitrogen ($\text{LN}_2$) for snap-freezing; QIAzol Lysis Reagent (store at 4 °C or room temperature per manufacturer).

### Equipment

- **CoSE SciSpinner MAX:** Dual-axis deterministic clinostat with 167 mm sample chamber diameter, maximum balanced payload capacity of 1 kg, independent geared stepper motors (0.05–5.000 rpm), detachable 9-axis IMU sensor module, 12 MP core camera with 850 nm IR illumination, and 1 Hz temperature/humidity logger.
- **Incubator / Environmental Chamber:** Internal dimensions $\ge 500 \times 500 \times 500\text{ mm}$ to clear the rotating outer frame; environmental operating limits 15–40 °C and 20–95% relative humidity (RH). Place the external control module outside the humidified/CO₂ chamber.
- **1*g* Control Frame:** Stationary vertical/horizontal rack placed inside the **same incubator or growth chamber** alongside the SciSpinner MAX so that 1*g* controls experience identical temperature, humidity, $\text{CO}_2$, and ambient/LED lighting.

### Software and programming

- **`scispinner-config.json`:** JSON configuration file defining axis speeds, run duration, LED channels, and camera intervals (template in [scispinner_config_template.json](file:///Users/drb_laptop/Documents/RPM_omics/scispinner_config_template.json)).
- **NASA OSDR BDME / ISA-Tab Checklist:** Use [osdr_metadata_checklist.csv](file:///Users/drb_laptop/Documents/RPM_omics/osdr_metadata_checklist.csv) to log all hardware, environmental, biological, and assay fields in real time.

---

## Step-by-step method details

### Step 1: Hardware installation and 9-axis IMU zero-*g* calibration

**Timing:** 30 min

Proper leveling and empirical zero-*g* calibration ensure that the time-averaged gravity vector ($\langle g \rangle$) is accurately measured rather than assumed.

1. Position the **SciSpinner MAX** mechanical frame inside the equilibrated incubator or growth chamber ($\ge 500 \times 500 \times 500\text{ mm}$), routing power and sensor cables through the chamber port to the **external control module**.
2. Level the baseplate using a bubble level and verify full 360° clearance of both inner and outer frames.
3. Mount the detachable **9-axis IMU sensor module** at the exact center of the sample stage.
4. Connect to the CoSE Web Interface and run the **Zero-*g* Offset Calibration** routine while the frame is stationary, then execute a 5 min test rotation using `scispinner-config.json` to confirm:
   a. Smooth, vibration-free stepper motor operation.
   b. Measured $\langle g \rangle \le 10^{-3}\ g$ at the center of rotation.
5. Record the **Hardware Serial/Firmware ID**, **Calibration Timestamp**, and **Baseline $\langle g \rangle$** in `osdr_metadata_checklist.csv` (`s_study.txt` Hardware & Environment fields).

> **CRITICAL:** Keep the external control module outside high-humidity or 5% $\text{CO}_2$ incubators to prevent electronics corrosion.

---

### Step 2: Sample pre-growth, baseline marking, and balanced mounting

**Timing:** 2 days pre-growth (plants) + 20 min mounting

1. **Pre-growth (Plant workflow):**
   a. Remove stratified plates from 4 °C and place them vertically in a growth room (e.g., 22 °C, 16 h light / 8 h dark, 120 μmol m⁻² s⁻¹ white LED) for 48 h to establish straight baseline root growth.
   b. *Alternative (Germination in 0g):* Transfer plates directly from 4 °C stratification onto the SciSpinner MAX to eliminate 1*g* gravitropic "memory" effects.
   c. Using a fine-tip marker or scalpel on the outside of the plate lid/base, mark the starting position of each primary root tip with a small horizontal line.
2. **Optional Module — Adherent cell culture preparation:**
   a. Seed cells (e.g., MCF 10A) into chamber flasks on slides (Thermo Fisher 170920) or T25 flasks and grow to desired confluency (~30–50%).
   b. Completely fill each flask with pre-warmed, $\text{CO}_2$-equilibrated medium, seal with a rubber stopper, and use a sterile needle/syringe to expel all air bubbles and release excess pressure.
   > **CRITICAL:** Even a single small air bubble inside a rotating liquid flask generates severe fluid shear stress that confounds microgravity responses. Inspect every flask under bright light before mounting.
3. **Mounting and load balancing:**
   a. Lock the experimental plates (or bubble-free flasks) into the SciSpinner MAX core holder, centering the region of interest (e.g., root tips) as close as possible to the **intersection of the two rotational axes** to minimize centrifugal acceleration ($a_c = \omega^2 r$).
   b. Verify total payload mass is **$\le 1\text{ kg}$** and symmetrically balanced across the core axis (add dummy counterbalance plates/flasks if needed).
   c. Place identical **1*g* static control plates/flasks** vertically in the 1*g* control frame inside the **same** incubator/chamber.
   d. If running a dark experiment, enclose the chamber or cover viewing windows with opaque blackout cloth and verify 0 μmol m⁻² s⁻¹ with a PAR meter.
4. Log **Genotype/Strain**, **Developmental Stage/Passage**, **Sample Count ($n$)**, **Plate/Flask Geometry**, and **Radial Offset ($r$)** in `osdr_metadata_checklist.csv`.

---

### Step 3: RPM configuration and run execution

**Timing:** 2–48 h (experiment-dependent)

1. Insert the USB drive containing `scispinner-config.json` (or upload via the CoSE Web Interface).
2. Confirm run parameters:
   a. **Inner / Outer Axis Speeds:** Asynchronous values (e.g., `1.370 rpm` / `0.830 rpm`).
   b. **LED / Dark Regime:** Configured fluence (e.g., `0` or `10 μmol m⁻² s⁻¹` white/RGBWW LED) and **850 nm IR LED** pulsed only during 12 MP camera capture if dark-imaging.
   c. **Logging:** Enable **1 Hz temperature & RH logging** and **IMU $\langle g \rangle$ logging** to CSV.
3. Start the run simultaneously with the 1*g* control timer.
4. *Optional:* Periodically inspect remote 12 MP time-lapse thumbnails and 1 Hz telemetry via the Web Interface without opening the incubator door.

> **Pause point:** The run proceeds autonomously for the programmed duration (e.g., 2 h, 20 h, or 48 h). Do not open the chamber unnecessarily, as thermal/humidity transients are logged and can affect both biology and lens condensation.

---

### Step 4: Rapid harvesting, imaging, and OSDR sample/assay logging

**Timing:** 30–60 min

1. **Stop rotation and harvest rapidly (Kinetics-guided Omics workflow):**
   a. *Kinetics-guided timepoints:* Monitor the 12 MP time-lapse stream to identify early tropic curvature inflection (typically **2 h or 6 h** post-onset) in addition to the **48 h** morphological endpoint, running dedicated replicate plates for early-inflection vs. endpoint harvests.
   b. Stop the SciSpinner MAX and immediately unmount plates/flasks.
   c. **CRITICAL:** Complete tissue excision/snap-freezing in **liquid nitrogen** (or cell lysis in **QIAzol**) within **<2 min** of stopping rotation to prevent rapid 1*g* gravity re-adaptation signaling from altering the transcriptome.
   d. Harvest 1*g* static controls in parallel using identical timing and handling. Record exact **Time-to-Freeze** and harvest timepoint for every sample in `osdr_metadata_checklist.csv`.
   e. Store frozen samples at **−80 °C** until RNA extraction (Qiagen RNeasy Micro/Plant Mini Kit with on-column DNase treatment).
   > **Pause point:** Samples can be stored at −80 °C for several months prior to RNA extraction and sequencing.
2. **Kinetic & endpoint phenomic imaging (Plant workflow):**
   a. Export the full **12 MP time-lapse stack** (every 10 min) alongside high-resolution endpoint plate scans (with scale bar) for kinetic curvature $\theta(t)$, bending rate ($\text{d}\theta/\text{d}t$), and circumnutation analysis in ImageJ/Fiji or SOAPP.
3. **Complete OSDR Assay & Data File metadata:**
   a. After RNA QC (Bioanalyzer/Fragment Analyzer; target **RIN $\ge 7.0$**) and Illumina sequencing (e.g., paired-end 75 bp or 150 bp), record **Extract Name**, **RIN**, **Library Prep Kit**, **Platform Name**, **Raw FASTQ filenames + MD5 checksums**, and **IMU/Environmental CSV filenames** in `osdr_metadata_checklist.csv` (`a_assay.txt` fields).

---

## Expected outcomes

- **Telemetry & Gravity Nullification:** The 9-axis IMU log confirms $\langle g \rangle \le 10^{-3}\ g$ across the run, with stable temperature ($\pm 0.5\ ^\circ\text{C}$) and RH ($\pm 5\%$) logged at 1 Hz.
- **Plant Root Phenomics:** In darkness under simulated 0*g*, *Arabidopsis* Col-0 roots lose vertical orientation beyond the baseline scratch mark, exhibiting significantly **increased Horizontal Growth Index (HGI)** and **decreased Vertical Growth Index (VGI)** and straightness compared to 1*g* dark controls. Adding white light at $\ge 10\ \mu\text{mol m}^{-2}\text{ s}^{-1}$ restores directional root growth away from light.
- **Transcriptomics (RNA-seq):** High-quality total RNA (RIN $\ge 7.0$) yielding differential expression of gravity-, cytoskeleton-, cell-wall-, and ROS/stress-responsive pathways (e.g., LINC-dependent or root-tip spaceflight-like signatures) suitable for meta-analysis in NASA OSDR / TOAST.

---

## Quantification and statistical analysis

1. **Root Morphometrics (ImageJ / Fiji & SOAPP):**
   a. Measure primary root length ($L$), vertical tip displacement ($L_y$), horizontal tip displacement ($L_x$), and chord length ($L_c$) from the baseline mark to the root tip.
   b. Calculate **$\text{VGI} = L_y / L$**, **$\text{HGI} = L_x / L$**, and **$\text{Straightness} = L_c / L$**.
   c. Compare RPM vs. 1*g* groups using two-tailed Student's *t*-test or ANOVA ($p < 0.05$; $n \ge 20\text{--}30$ seedlings per condition across $\ge 3$ biological replicates).
2. **RNA-seq & OSDR Integration:**
   a. Process raw FASTQ files using the **NASA GeneLab RNA-seq Consensus Pipeline** (adapter trimming, STAR alignment, RSEM quantification, DESeq2 normalization).
   b. For multi-factorial designs (e.g., Gravity × Genotype or Gravity × Light), fit an interaction model ($\sim \text{Gravity} + \text{Factor} + \text{Gravity}:\text{Factor}$).
   c. Package `i_investigation.txt`, `s_study.txt`, `a_assay.txt`, raw FASTQ files, IMU CSVs, and morphometric tables for upload via the **NASA OSDR BDME** portal.

---

## Limitations

- **Radial Acceleration Gradient:** Samples placed far from the center of rotation experience residual centrifugal acceleration ($a_c = \omega^2 r$); keep sample chambers compact and centered within the 167 mm stage.
- **Spaceflight Factors Not Replicated:** Ground-based RPMs do not replicate spaceflight ionizing radiation, launch hypergravity/vibration, or microgravity-induced convective gas-exchange boundary layer changes (which can alter root/shoot hypoxia and ROS responses).
- **Wavelength-Specific Caveats:** As observed in previous SciSpinner MAX studies, certain phototropic behaviors (e.g., lateral blue-light root attraction seen on the ISS) may differ on an RPM due to differences in background stress or gravity-nullification mechanics.

---

## Troubleshooting

### Problem 1
High residual $\langle g \rangle$ ($> 10^{-3}\ g$) or stepper motor vibration/stalling during rotation (Step 1 / Step 3).

### Potential solution
- Verify total payload mass is $\le 1\text{ kg}$ and symmetrically balanced around the core axis using dummy plates/flasks.
- Ensure inner and outer axis speeds in `scispinner-config.json` are **asynchronous** (avoid equal or integer-multiple rpm values that cause periodic locking).
- Re-run the 9-axis IMU zero-*g* offset calibration on a level surface.

### Problem 2
Condensation on Petri dish lids or fogging of the 12 MP core camera lens during time-lapse imaging (Step 3).

### Potential solution
- Pre-equilibrate plates and the SciSpinner MAX inside the incubator for at least 1 h before sealing and starting rotation.
- Use breathable Micropore tape rather than airtight parafilm on plant plates, and avoid opening the incubator door mid-run.

### Problem 3
Cell detachment or unexpected stress-gene induction in liquid/adherent cell cultures (Step 2 / Step 3).

### Potential solution
- Inspect every chamber flask for microscopic air bubbles after stoppering; use a sterile syringe to top off medium and expel all gas before mounting.

### Problem 4
*Arabidopsis* roots grow straight downward in the RPM despite dark settings (Step 3 / Step 4).

### Potential solution
- Check for ambient light leaks into the incubator (even $1\text{--}10\ \mu\text{mol m}^{-2}\text{ s}^{-1}$ white light can partially/fully compensate for simulated 0*g* in roots).
- Ensure the growth medium is ammonium-free if testing subtle phototropic/gravitropic bending, and consider germinating seeds directly on the RPM to eliminate 1*g* gravitropic memory.

### Problem 6
Specular glare from 850 nm IR LEDs on Petri dish lids or uneven RGBW fluence across outer plate slots (Step 3).

### Potential solution
- Place a matte black, non-reflective backing behind the agar plate and verify camera angle/exposure during the 5 min pre-run test.
- Measure PAR fluence at each plate slot inside the core with a quantum sensor and center experimental seedlings in the uniform central zone.

---

## Resource availability

### Lead contact
Further information and requests for resources should be directed to the lead contact, Dr. Richard J. Barker (ORCID: `0000-0001-5681-9857`).

### Materials availability
CoSE SciSpinner MAX hardware, 9-axis IMU modules, and technical manuals are available through Collaborative Science Environment (CoSE; https://cosecloud.com; `info@cosecloud.com`).

### Data and code availability
- Hardware design files, 3D-clinostat utilities, and analysis code: https://github.com/dr-richard-barker/3D_clinostat
- OSDR metadata checklist and `scispinner-config.json` template: included in this repository (`osdr_metadata_checklist.csv`, `scispinner_config_template.json`).
- Processed spaceflight and ground-analogue transcriptomic datasets are archived at NASA OSDR (https://osdr.nasa.gov/) and explorable via TOAST (https://github.com/dr-richard-barker/).

---

## Acknowledgments

*[Add funding sources, e.g., NASA Space Biology grants, Purdue University / UW-Madison support, and CoSE collaborators.]*

## Author contributions

*[Specify CRediT roles: Conceptualization, Methodology, Investigation, Data Curation, Writing – Original Draft, Writing – Review & Editing.]*

## Declaration of interests

R.J.B. is the founder of Collaborative Science Environment (CoSE), which develops the SciSpinner hardware platform.

---

## References

1. Caponi, J.J., Shmushkis, J., Geissler, H., Post, M.J., Jackisch, L., and Mall, E.M. (2023). Protocol for differentiation of bovine adipogenic progenitor cells embedded in alginate sheets. *STAR Protocols* 4, 102143. https://doi.org/10.1016/j.xpro.2023.102143
2. Rutter, L., Barker, R., Bezdan, D., Cope, H., Costes, S.V., Degoricija, L., et al. (2020). A New Era for Space Life Science: International Standards for Space Omics Processing. *Patterns* 1, 100148. https://doi.org/10.1016/j.patter.2020.100148
3. Barker, R., Lombardino, J., Rasmussen, K., and Gilroy, S. (2020). Test of Arabidopsis Space Transcriptome: A Discovery Environment to Explore Multiple Plant Biology Spaceflight Experiments. *Frontiers in Plant Science* 11, 147. https://doi.org/10.3389/fpls.2020.00147
4. Neelam, S., Richardson, B., Barker, R., Udave, C., Gilroy, S., Cameron, M.J., Levine, H.G., and Zhang, Y. (2020). Changes in Nuclear Shape and Gene Expression in Response to Simulated Microgravity Are LINC Complex-Dependent. *Int. J. Mol. Sci.* 21, 6762. https://doi.org/10.3390/ijms21186762
5. Overbey, E.G., Saravia-Butler, A.M., Zhang, Z., et al. (2021). NASA GeneLab RNA-seq consensus pipeline: Standardized processing of short-read RNA-seq data. *iScience* 24, 102361. https://doi.org/10.1016/j.isci.2021.102361
6. Barker, R., Kruse, C.P.S., Johnson, C., et al. (2023). Meta-analysis of the space flight and microgravity response of the Arabidopsis plant transcriptome. *npj Microgravity* 9, 21. https://doi.org/10.1038/s41526-023-00247-6
7. David, R., et al. (2025). Light is sufficient to compensate for random positioning machine-simulated microgravity in plant roots. *npj Microgravity* 11, 28. https://doi.org/10.1038/s41526-025-00493-w
8. Barker, R.J., et al. (2026). Enhancing Spaceflight Imaging Data Using Simple Online Automated Plant Phenomics (SOAPP). *Gravitational and Space Research* 14. https://doi.org/10.2478/gsr-2026-0008

// The DC04 study with Yld2000-2D. Storyboard: studies/dc04/storyboard.md. Numbers and pictures
// come from scripts/overview/dc04.py and setup_model.py, in public/.
import React from "react";
import {AbsoluteFill, Img, Series, staticFile, useCurrentFrame} from "remotion";
import story from "../public/story.json";
import places from "../public/setup/anchors.json";
import {BIAXIAL, Band, Curve, Dot, FREE, INK, Key, Label, Page, Plot, REGION, SOFT, Word, YLD, grow} from "./kit";

const data = story as any;
const angles: number[] = data.angles;
const mean = (v: number[]) => v.reduce((a, b) => a + b) / v.length;
const TURN = 120; // frames of the turn of the setup, at most 5 s
const SHOWN: [string, string, string][] = [["30-1", "30°", "#00a888"], ["45-3", "45°", "#6a4ce2"], ["60-1", "60°", "#b8860b"]];

const Question = () => {
  const f = useCurrentFrame();
  const big = {position: "absolute" as const, left: 140, right: 140};
  return (
    <AbsoluteFill style={{background: "white", fontFamily: "Inter, 'Noto Sans', sans-serif", color: INK}}>
      <div style={{...big, top: 250, fontSize: 84, fontWeight: 800, lineHeight: 1.15}}>Pull a sheet of steel, and it depends on the direction how it yields and how it thins.</div>
      <div style={{...big, top: 640, fontSize: 54, lineHeight: 1.35, opacity: grow(f, 45)}}>Can a few tests on notched specimens show this for all directions?</div>
      <div style={{...big, top: 850, fontSize: 36, color: SOFT, opacity: grow(f, 75)}}>DC04 steel, real tests. The material model is Yld2000-2D.</div>
    </AbsoluteFill>
  );
};

const Setup = () => {
  const f = useCurrentFrame();
  const k = Math.min(TURN - 1, f);
  const spot = (name: string): [number, number] => {
    const [x, y] = (places as any).frames[k][name];
    return [x * 1920, y * 1080];
  };
  const by = (name: string, dx: number, dy: number): [number, number] => [spot(name)[0] + dx, spot(name)[1] + dy];
  return (
    <AbsoluteFill>
      <Img src={staticFile(`setup/frame_${String(k + 1).padStart(4, "0")}.png`)} style={{position: "absolute", width: 1920, height: 1080}} />
      <div style={{position: "absolute", left: 0, top: 0, width: 1920, height: 140, background: "white", opacity: 0.93}} />
      <Label at={spot("specimen")} to={by("specimen", 360, 0)} text={"Notched specimen"} opacity={grow(f, 112)} />
      <Label at={spot("straight")} to={by("straight", 330, -150)} text={"Camera, straight"} opacity={grow(f, 130)} />
      <Label at={spot("across")} to={by("across", -430, -40)} text={"Camera, 11.6° across"} opacity={grow(f, 145)} />
      <Caption captions={[[0, "A machine pulls a notched sheet, and two cameras watch it"], [200, "From the images we get the strain in 17,000 points."]]} />
      <Note text="3D model, to scale from the calibration of the cameras. The machine is simplified." />
    </AbsoluteFill>
  );
};

const Caption: React.FC<{captions: [number, string][]}> = ({captions}) => {
  const f = useCurrentFrame();
  const [from, text] = [...captions].reverse().find(([at]) => f >= at) ?? captions[0];
  return <div style={{position: "absolute", left: 90, right: 90, top: 50, fontFamily: "Inter, 'Noto Sans', sans-serif", fontSize: 50, fontWeight: 700, color: INK, opacity: grow(f, from, 10)}}>{text}</div>;
};
const Note: React.FC<{text: string}> = ({text}) => <div style={{position: "absolute", left: 60, bottom: 34, padding: "8px 18px", borderRadius: 10, background: "rgba(255,255,255,0.85)", fontFamily: "Inter, 'Noto Sans', sans-serif", fontSize: 28, color: SOFT}}>{text}</div>;

const Strain = () => {
  const f = useCurrentFrame();
  const part = Math.min(1, Math.max(0, (f - 20) / 200));
  const picture = Math.round(part * 179);
  return (
    <Page captions={[[0, "Seven tests: the pull is 30, 45 or 60° from the rolling direction"], [215, "Many different strains in one test, and the force for each image"]]} note="Measured strain on the deformed specimen, not magnified. One of the tests at each angle is shown.">
      <Img src={staticFile(`strain/${String(picture).padStart(4, "0")}.jpg`)} style={{position: "absolute", left: 60, top: 215, width: 1800}} />
      {SHOWN.map(([, name, color], i) => (
        <div key={name} style={{position: "absolute", left: 60 + 300 + 622 * i - 70, top: 168, width: 140, textAlign: "center", fontSize: 40, fontWeight: 700, color}}>{name}</div>
      ))}
      <div style={{position: "absolute", left: 1330, top: 700, width: 440, fontSize: 28, color: INK}}>
        Strain along the pull
        <div style={{height: 28, marginTop: 10, background: "linear-gradient(90deg,#440154,#3b528b,#21918c,#5ec962,#fde725)"}} />
        <div style={{display: "flex", justifyContent: "space-between", color: SOFT}}><span>0%</span><span>8%</span><span>16%</span></div>
      </div>
      <Plot left={180} top={690} width={1020} height={210} xs={[0, 1.3]} ys={[0, 16]} xticks={[0, 0.25, 0.5, 0.75, 1, 1.25]} yticks={[0, 5, 10, 15]} title="Force, kN" xname="Lengthening of the measured region, mm">
        {SHOWN.map(([test, , color]) => <Curve key={test} x={[0, ...data.tests[test].longer]} y={[0, ...data.tests[test].force]} color={color} part={part} width={5} />)}
      </Plot>
    </Page>
  );
};

/** What the r-value is: two strips, seen from the front and from the edge. */
const Meaning = () => {
  const f = useCurrentFrame();
  const p = grow(f, 30, 70);
  const strip = (x: number, across: number, through: number, name: string, text: string, from: number) => {
    const w = 230 * (1 - across * p), t = 90 * (1 - through * p), h = 380 * (1 + 0.25 * p);
    return (
      <g transform={`translate(${x} 560)`}>
        <rect x={-w / 2 - 110} y={-h / 2} width={w} height={h} fill="#c9d1da" stroke={INK} strokeWidth={4} />
        <rect x={150 - t / 2} y={-h / 2} width={t} height={h} fill="#8b97a5" stroke={INK} strokeWidth={4} />
        <text x={-110} y={300} fontSize={30} fill={SOFT} textAnchor="middle">front</text>
        <text x={150} y={300} fontSize={30} fill={SOFT} textAnchor="middle">edge</text>
        <text x={20} y={370} fontSize={46} fontWeight={700} textAnchor="middle" fill={INK} opacity={grow(f, from)}>{name}</text>
        <text x={20} y={422} fontSize={36} textAnchor="middle" fill={INK} opacity={grow(f, from)}>{text}</text>
      </g>
    );
  };
  return (
    <Page captions={[[0, "The r-value: does the sheet get narrower, or thinner?"]]} note="Sketch, magnified">
      <svg width={1920} height={1080} style={{position: "absolute"}}>
        {strip(520, 0.2, 0.2, "r = 1", "equally narrower and thinner", 60)}
        {strip(1360, 0.27, 0.13, "r = 2", "mostly narrower, better for forming", 80)}
      </svg>
    </Page>
  );
};

const RED = "Notched tests only";
const BLUE = "With bulge test and 0° curve";
const range = (sets: number[][], pick: (...v: number[]) => number) => sets[0].map((v, i) => pick(v, sets[1][i]));

const Fits = () => {
  const f = useCurrentFrame();
  const {yld, bulgelaw} = data.fits;
  return (
    <Page captions={[[0, "Fitted to notched tests only, the r-value at 45° is too high"], [130, "The stress in biaxial tension is about 4% too low, but the force fits"], [260, "Hold one biaxial point and the curve at 0°, and r comes down"]]} note="Real tests, material model Yld2000-2D. Bands: the same fit to three other notched tests. The bulge test gives the biaxial point.">
      <Key left={170} top={180} items={[{color: INK, name: "Separate tensile tests", diamond: true}, {color: FREE, name: RED, from: 25}, {color: YLD, name: BLUE, from: 260}]} />
      <Plot left={170} top={330} width={960} height={520} xs={[-4, 94]} ys={[1, 2.8]} xticks={[0, 15, 30, 45, 60, 75, 90]} yticks={[1, 1.5, 2, 2.5]} title="r-value" xname="Angle to the rolling direction, degrees">
        <Band x={angles} low={range(yld.r, Math.min)} high={range(yld.r, Math.max)} color={FREE} opacity={grow(f, 80)} />
        <Band x={angles} low={range(bulgelaw.r, Math.min)} high={range(bulgelaw.r, Math.max)} color={YLD} opacity={grow(f, 320)} />
        <Curve x={angles} y={yld.r[0]} color={FREE} part={grow(f, 25, 45)} />
        <Curve x={angles} y={bulgelaw.r[0]} color={YLD} part={grow(f, 268, 45)} />
        {[0, 45, 90].map((a, i) => <Dot key={a} x={a} y={mean(data.dogbones[i])} color={INK} diamond opacity={grow(f, 6 + 6 * i)} />)}
        <Word x={45} y={yld.r[0][9]} dy={-34} anchor="middle" color={FREE} opacity={grow(f, 70)}>{yld.r[0][9].toFixed(2)}</Word>
        <Word x={45} y={bulgelaw.r[0][9]} dy={-30} anchor="middle" color={YLD} opacity={grow(f, 312)}>{bulgelaw.r[0][9].toFixed(2)}</Word>
        <Word x={45} y={mean(data.dogbones[1])} dy={52} anchor="middle" opacity={grow(f, 18)}>{mean(data.dogbones[1]).toFixed(2)}</Word>
      </Plot>
      <div style={{position: "absolute", inset: 0, opacity: grow(f, 125)}}>
        <Plot left={1330} top={330} width={440} height={520} xs={[-0.5, 1.5]} ys={[1, 1.2]} xticks={[0, 1]} xlabels={["notched only", "bulge held"]} yticks={[1, 1.05, 1.1, 1.15, 1.2]} title="Biaxial stress / tension at 0°">
          <Curve x={[-0.5, 1.5]} y={[1.13, 1.13]} color={INK} part={grow(f, 135, 30)} width={4} dash="14 12" />
          <Word x={-0.45} y={1.13} dy={-18} opacity={grow(f, 150)}>Bulge test, 1.13</Word>
          <Dot x={0} y={yld.biaxial[0]} color={FREE} size={18} opacity={grow(f, 155)} />
          <Word x={0} y={yld.biaxial[0]} dy={58} anchor="middle" color={FREE} opacity={grow(f, 155)}>{yld.biaxial[0].toFixed(2)}</Word>
          <Dot x={1} y={bulgelaw.biaxial[0]} color={YLD} size={18} opacity={grow(f, 275)} />
        </Plot>
      </div>
    </Page>
  );
};

const Check = () => {
  const f = useCurrentFrame();
  const columns: [string, string, string, number][] = [["measured", "Measured", INK, 0], ["dogbone", "Tensile and bulge tests", INK, 50], ["notched-set1", RED, FREE, 80], ["bulge", "Notched, bulge, 0° curve", YLD, 110]];
  const scale = (left: number, colours: string, ends: string[], name: string, from: number) => (
    <div style={{position: "absolute", left, top: 872, width: 420, fontSize: 26, opacity: grow(f, from)}}>
      {name}
      <div style={{height: 20, marginTop: 6, background: `linear-gradient(90deg,${colours})`}} />
      <div style={{display: "flex", justifyContent: "space-between", color: SOFT}}>{ends.map((e) => <span key={e}>{e}</span>)}</div>
    </div>
  );
  return (
    <Page captions={[[0, "Does the fit predict the strain across the width?"], [135, "With both held, the error is smallest in both tests"], [235, "DN-45-4 was not in the fit. We do not know which input helps most."]]} note="Predictions: FE simulations with the measured motion, then the same DIC. RMS error over the whole field, last load step.">
      {columns.map(([name, head, color, from], i) => (
        <div key={name} style={{position: "absolute", left: 60 + 455 * i + (i ? 15 : 0), top: 185, width: 420, opacity: grow(f, from)}}>
          <div style={{fontSize: 30, fontWeight: 700, color, textAlign: "center"}}>{head}</div>
          {[["45-3", "in the fit"], ["45-4", "not in the fit"]].map(([test, seen]) => (
            <div key={test} style={{marginTop: 22}}>
              <Img src={staticFile(`maps/${test}_${name}.png`)} style={{width: 420, display: "block"}} />
              <div style={{fontSize: 32, marginTop: 8, textAlign: "center", fontWeight: name === "bulge" ? 700 : 400}}>{i ? `${data.maps[test][name].toFixed(0)} microstrain` : `DN-${test}, ${seen}`}</div>
            </div>
          ))}
        </div>
      ))}
      {scale(60, "#440154,#3b528b,#21918c,#5ec962,#fde725", ["-8%", "-4%", "0%"], "Strain across the width", 0)}
      {scale(985, "#053061,#4393c3,#f7f7f7,#d6604d,#67001f", ["-0.5%", "0%", "0.5%"], "Predicted less measured", 50)}
      <div style={{position: "absolute", left: 1440, top: 872, width: 430, fontSize: 28, lineHeight: 1.3, opacity: grow(f, 150)}}>Along the pull, the tensile and bulge set is 6 to 9% closer.</div>
    </Page>
  );
};

const Changing = () => {
  const f = useCurrentFrame();
  const {levels} = data.work;
  const curves: [string, string, string, number][] = [["bulge", "Biaxial (bulge test)", BIAXIAL, 20], ["45", "Tension at 45°", "#00a888", 60], ["90", "Tension at 90°", "#b8860b", 75]];
  return (
    <Page captions={[[0, "Why? Distortional hardening: the yield surface changes shape"], [110, "Mostly in biaxial tension. Our model assumes isotropic hardening."]]} note="Real tests, mean of three tensile tests at each angle and of two bulge tests. Also called differential hardening.">
      <Plot left={200} top={280} width={1180} height={570} xs={[0, 62]} ys={[0.98, 1.27]} xticks={[0, 10, 20, 30, 40, 50, 60]} yticks={[1, 1.05, 1.1, 1.15, 1.2, 1.25]} title="Stress, relative to tension at 0°" xname="Plastic work, MPa">
        {curves.map(([key, name, color, from]) => (
          <g key={key}>
            <Curve x={levels} y={data.work[key]} color={color} part={grow(f, from, 60)} />
            <Word x={62} y={data.work[key][levels.length - 1]} dy={11} color={color} opacity={grow(f, from + 45)}>{name}</Word>
          </g>
        ))}
        <Curve x={[0, 62]} y={[1.13, 1.13]} color={SOFT} part={grow(f, 115, 30)} width={4} dash="14 12" />
        <Word x={61} y={1.13} dy={-16} anchor="end" color={SOFT} opacity={grow(f, 135)}>1.13, held in the fits</Word>
      </Plot>
    </Page>
  );
};

const Part = () => {
  const f = useCurrentFrame();
  const {truth, fit, seen, work} = data.surface;
  const [from, to] = seen;
  return (
    <Page captions={[[0, "A notched test sees only a part of the yield surface"], [120, "There, a wrong surface agrees within 2%, and the force still fits"], [240, "But its slope is different, and the slope gives the r-value"]]} note={`Simulated steel with distortional hardening as in DC04, exact strain. Yield surface at ${work.toFixed(0)} MPa of plastic work.`}>
      <Key left={200} top={180} items={[{color: INK, name: "True surface"}, {color: REGION, name: "Seen by the test DN-45-3", from: 55}, {color: FREE, name: "Fitted to simulated notched tests", from: 120}]} />
      <Plot left={200} top={330} width={1130} height={520} xs={[0, 460]} ys={[0, 230]} xticks={[0, 100, 200, 300, 400]} yticks={[0, 50, 100, 150, 200]} title="Shear stress, MPa" xname="Stress along and across rolling, equal, MPa">
        <Curve x={truth[0].slice(from, to + 1)} y={truth[1].slice(from, to + 1)} color={REGION} part={grow(f, 55, 30)} width={34} opacity={0.35} />
        <Curve x={truth[0]} y={truth[1]} color={INK} part={grow(f, 8, 50)} />
        <Curve x={fit[0]} y={fit[1]} color={FREE} part={grow(f, 125, 60)} />
        <Word x={6} y={truth[1][0]} dy={-18} opacity={grow(f, 30)}>Shear</Word>
        <Word x={truth[0][180]} y={0} dx={14} dy={-24} opacity={grow(f, 50)}>Biaxial tension</Word>
      </Plot>
      <div style={{position: "absolute", left: 1440, top: 330, width: 420, fontSize: 38, lineHeight: 1.4, opacity: grow(f, 245)}}>
        <div style={{fontWeight: 700}}>r-value at 45°</div>
        <div>True: {data.surface.r[0].toFixed(1)}</div>
        <div style={{color: FREE}}>Fit: {data.surface.r[1].toFixed(1)}</div>
      </div>
    </Page>
  );
};

const Pattern = () => {
  const f = useCurrentFrame();
  const kinds: [string, string, string][] = [["yld", RED, FREE], ["bulge", "With bulge test", BIAXIAL], ["bulgelaw", BLUE, YLD]];
  const groups: [string, string, number, [number, number]][] = [["fixed", "Simulated: isotropic hardening", 10, [1.35, 1.35]], ["full", "Simulated: distortional hardening", 80, [Math.min(...data.r45), Math.max(...data.r45)]], ["real", "Real tests, DC04", 160, [mean(data.dogbones[1]), mean(data.dogbones[1])]]];
  return (
    <Page captions={[[0, "With isotropic hardening, every fit finds the right r-value"], [80, "With distortional hardening r is too high, and the bulge test helps"], [160, "The real tests show the same pattern, but not the same size"], [260, "So distortional hardening is a part of the explanation, not all of it"]]} note="Grey: the true r-value, for distortional hardening its range, for DC04 the tensile tests. Simulated tests with images and noise.">
      <Key left={170} top={180} items={kinds.map(([, name, color]) => ({color, name}))} />
      <Plot left={170} top={330} width={1600} height={540} xs={[-0.5, 2.5]} ys={[1, 3]} xticks={[0, 1, 2]} xlabels={groups.map(([, name]) => name)} yticks={[1, 1.5, 2, 2.5, 3]} title="r-value at 45°">
        {groups.map(([group, , from, [low, high]], i) => (
          <g key={group}>
            <Band x={[i - 0.36, i + 0.36]} low={[low - 0.012, low - 0.012]} high={[high + 0.012, high + 0.012]} color="#333333" opacity={2 * grow(f, from)} />
            {kinds.map(([kind, , color], j) => (
              <g key={kind}>
                <Dot x={i + 0.22 * (j - 1)} y={data.pattern[group][kind]} color={color} size={18} opacity={grow(f, from + 12 + 14 * j)} />
                <Word x={i + 0.22 * (j - 1)} y={data.pattern[group][kind]} dy={-30} anchor="middle" color={color} opacity={grow(f, from + 12 + 14 * j)}>{data.pattern[group][kind].toFixed(2)}</Word>
              </g>
            ))}
          </g>
        ))}
      </Plot>
    </Page>
  );
};

const Early = () => {
  const f = useCurrentFrame();
  const lines: [string, string, string, number, number][] = [["fixed", "Simulated: isotropic hardening", SOFT, 20, 11], ["full", "Simulated: distortional hardening", FREE, 90, 11], ["set2", "Real tests, two sets", INK, 180, -9], ["set1", "", INK, 180, 31]];
  return (
    <Page captions={[[0, "A test: only the late load steps count in the fit"], [90, "Distortional hardening: r falls. Isotropic hardening: r stays."], [180, "In the real tests r falls too"], [265, "This fits distortional hardening, but it is no proof"]]} note="Late: from 10 MPa of plastic work. Simulated: exact strain. With noise, most fits with distortional hardening did not converge.">
      <Key left={170} top={180} items={lines.filter(([, name]) => name).map(([, name, color, from]) => ({color, name, from}))} />
      <Plot left={170} top={330} width={1300} height={540} xs={[-0.3, 1.3]} ys={[1, 3.1]} xticks={[0, 1]} xlabels={["All load steps", "Late load steps only"]} yticks={[1, 1.5, 2, 2.5, 3]} title="r-value at 45°">
        {lines.map(([key, , color, from, dy]) => (
          <g key={key}>
            <Curve x={[0, 1]} y={data.early[key]} color={color} part={grow(f, from + 10, 40)} />
            {[0, 1].map((k) => <Dot key={k} x={k} y={data.early[key][k]} color={color} size={16} opacity={grow(f, from + 45 * k)} />)}
            {key !== "set1" && <Word x={0} y={data.early[key][0]} dx={-24} dy={11} anchor="end" color={color} opacity={grow(f, from)}>{data.early[key][0].toFixed(2)}</Word>}
            <Word x={1} y={data.early[key][1]} dx={24} dy={dy} color={color} opacity={grow(f, from + 45)}>{data.early[key][1].toFixed(2)}</Word>
          </g>
        ))}
      </Plot>
    </Page>
  );
};

const End = () => {
  const f = useCurrentFrame();
  const lines: [string, string, string][] = [
    ["Notched tests need a partner", "Alone, they do not determine Yld2000-2D. A biaxial point and the curve at 0° bring r at 45° closer to the tensile tests.", YLD],
    ["The trends count more than the exact numbers", "One steel, and older tests: some with poor calibration, bending out of the plane, limited depth of field. Strain calculation at the edges alone moves r at 45° by 0.1.", INK],
    ["Open", "What else raises r at 45°, and which of the two inputs helps most.", INK],
  ];
  return (
    <Page captions={[[0, "What we learned"]]} note="OpenVFM, study of DC04 steel">
      {lines.map(([head, text, color], i) => (
        <div key={head} style={{position: "absolute", left: 150, right: 150, top: 200 + [0, 235, 525][i], opacity: grow(f, 15 + 50 * i)}}>
          <div style={{fontSize: 54, fontWeight: 800, color}}>{head}</div>
          <div style={{fontSize: 42, marginTop: 8, lineHeight: 1.35}}>{text}</div>
        </div>
      ))}
    </Page>
  );
};

/** Fades to white and back, so that the text of two scenes never overlaps. */
const FADE = 8;
const Faded: React.FC<{length: number; first: boolean; last: boolean; children: React.ReactNode}> = ({length, first, last, children}) => {
  const f = useCurrentFrame();
  return <AbsoluteFill style={{opacity: (first ? 1 : grow(f, 0, FADE)) * (last ? 1 : 1 - grow(f, length - FADE, FADE))}}>{children}</AbsoluteFill>;
};
const SCENES: [React.FC, number][] = [[Question, 180], [Setup, 330], [Strain, 330], [Meaning, 210], [Fits, 400], [Check, 345], [Changing, 260], [Part, 350], [Pattern, 370], [Early, 340], [End, 330]];
export const LENGTH = SCENES.reduce((n, [, d]) => n + d, 0);

export const Overview = () => (
  <AbsoluteFill style={{background: "white"}}>
    <Series>
      {SCENES.map(([Scene, length], i) => (
        <Series.Sequence key={i} durationInFrames={length}>
          <Faded length={length} first={i === 0} last={i === SCENES.length - 1}><Scene /></Faded>
        </Series.Sequence>
      ))}
    </Series>
  </AbsoluteFill>
);

import {Composition} from "remotion";
import {LENGTH, Overview} from "./Dc04";

export const Root = () => <Composition id="Overview" component={Overview} durationInFrames={LENGTH} fps={30} width={1920} height={1080} />;

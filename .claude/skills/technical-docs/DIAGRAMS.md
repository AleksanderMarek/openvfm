# Diagrams

Use Mermaid in a ` ```mermaid ` block, which GitHub draws. A diagram shows a process, a loop or how parts connect. The story of a decision and a plain sequence of steps are text.

## Two levels

- **Overview**, for a README or basic architecture: up to about 8 boxes, each with a phrase which a new reader understands.
- **Technical**, for a page with details: more boxes, grouped with `subgraph`. Above about 20 boxes, split it.

## Rules

- **Top to bottom** (`flowchart TD`). A page is narrow, so a wide diagram shrinks until nobody can read it. Left to right only for up to 4 boxes with short labels.
- One idea in each diagram, with a sentence above it which says what to look for.
- Labels use the words of the text, not names from the code. Label an arrow if its meaning is not obvious.
- Put labels with brackets, commas or symbols in quotes: `A["Displacements (Ux, Uy)"]`. Do not use `end` as an id.
- **A loop can be drawn upside down** if a separate input box points into its middle. Name that input in a label instead, as the force in the second example.
- Leave colours to the theme, so that the diagram works in light and dark mode.

## Check

Draw every new or changed diagram and look at the pictures (`page-1.png`, ...). A page is about 800 pixels wide, and a wider picture is shrunk to that. Done when all labels are readable and no arrow is ambiguous.

```sh
PUPPETEER_EXECUTABLE_PATH=$(command -v google-chrome) npx -y @mermaid-js/mermaid-cli -i page.md -o /tmp/page.png
```

## Example of an overview

```mermaid
flowchart TD
  A["Measure displacements with DIC"] --> B["Calculate strain"]
  B --> C["Calculate stress with the current parameters"]
  P["First guess of the parameters"] --> C
  C --> D{"Is the stress in equilibrium<br/>with the measured force?"}
  D -- No --> E["Change the parameters"]
  E --> C
  D -- Yes --> F["Material parameters found"]
```

## Example of a technical diagram

```mermaid
flowchart TD
  subgraph data ["1. From measurement to deformation"]
    U["Displacements in the plane"] --> FIT["Local fit of displacements"]
    W["Displacement out of the plane"] --> BEND["Strain caused by bending"]
    FIT --> F["Deformation gradient F"]
    BEND --> F
  end
  subgraph prep ["2. Preparation, done once"]
    F --> INC["Strain increments in the material frame"]
    F --> MAP["Mapping of the virtual fields"]
  end
  subgraph fit ["3. Identification, repeated"]
    P["Parameters"] --> S["Stress"]
    INC --> S
    S --> IVW["Internal virtual work"]
    MAP --> IVW
    IVW --> R{"Equal to the external virtual<br/>work of the measured force?"}
    R -- "No: change the parameters" --> P
  end
  R -- "Yes" --> OUT["Material parameters found"]
```

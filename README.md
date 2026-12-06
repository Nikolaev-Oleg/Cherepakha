# Cherepakha
Virtual agent called Cherepakha finds its path on a map of White sea surface temperatures


## Methods 
To simulate temperature-constrained _Dermochelys coriacea_ dispersal, we implemented a grid-based individual-based movement model (Cherepakha algorithm) operating across two spatially aligned raster layers: a sea surface temperature (SST) grid and a distance-to-target grid. 
On a distance-to target grid the Dijkstra distance was measured from [**70.2265, 33.1474**]. The coastlines were considered as constraints. Euclidean distance between pixels was applied, i.e. pixel diagonal was considered sqrt(2) times as large as its side.
For an SST grid, the Multi-scale Ultra-high Resolution (MUR) SST Analysis fv04.1 data with daily time resolution for 2003–2026 was downloaded from NOAA ERDDAP website (https://coastwatch.pfeg.noaa.gov/erddap, accessed 15.11.2026).
The download was temporarily constrained by May 20 – September 20 each year and spatially constrained by [**63.23861, 31.7313**] and [**70.77235, 44.96159**]. 

At each discrete time step, the virtual agent evaluates its immediate 8-cell Moore neighborhood, excluding grid boundaries, terrestrial barriers, thermally unsuitable cells below the critical temperature threshold (Tlimit), previously visited cells (to prevent cyclic looping), and cells previously marked as dead-ends.
Next, the agent advances to the adjacent suitable cell that minimizes the remaining distance to the target, breaking ties uniformly at random. If the agent encounters a spatial or thermal dead-end (i.e., no suitable neighboring cells remain), it marks its current coordinate as a dead-end, backtracks one step along its trajectory, and initiates a temporary random walk for 10 steps to escape local coastal or thermal traps before resuming directed navigation. 
The simulation terminates when the agent reaches the destination, exceeds the maximum allowed number of steps set to 1000, or surpasses the maximum cumulative distance threshold. The maximum number of steps was implemented to avoid infinite stacking of the virtual agent near the unavoidable thermal constraints.

On a single daily SST grid, the virtual agent was allowed to pass not more than 100 km, consistent with the maximum distance a turtle can cover daily. If the destination was not reached within this constraint, the final position was marked as a checkpoint, the next daily SST grid was uploaded and the movement was recovered from the last checkpoint. The process lasted until either the destination was reached or the set of grids for the current year was over.

As we were interested in when the turtle finally reached the White sea rather than when it left the Gulfstream, the virtual agent moved backwards in time starting from each date from May 20 to September 20 till May 20. If the destination was not reached until May 20, we considered it unreachable from the current starting timepoint.
Thus, for each starting timepoint, we obtained a track of the virtual agent, which either reached the destination or not. The number of steps for the current track (**Ncurrent**) was compared to the minimum number of steps required with no thermal constraints (**Nmin**). The proportion of **Nmin/Ncurrent** is referred to as relative track length (**RTL**) and is a measure of the destination reachability. For the tracks which did not reach the destination, **RLT** was set to 0.

## Results
Until 2013, sea surface temperatures were always insufficient for _D. coriacea_ to enter White Sea. Since 2013 till 2021 approximately each second year was suitable for entering the aquatory. From 2022 till 2026, there were 14 – 60 days suitable for entering the White Sea each year (Fig. 1). RTL was growing significantly during 2003 – 2026 (Rs = 0.278, p < 0.0001), reflecting growing suitability of the White Sea for  _D. coriacea_.

<img width="1687" height="1687" alt="CherepakhaV3" src="https://github.com/user-attachments/assets/fa49e610-af32-4726-b2f6-97c4940e9ef3" />

**Fig.1.** _Suitability of the White Sea for D. coriacea. Upper panel: relative track length (RTL) of the virtual agent. The greater is RTL, the shorter and supposedly more probable the track from Gulfstream to the White Sea. Lower panel: the distribution of daily RTL over the studied time period. Large yellow points indicate mean per-year RTL._

## Implementation

**dijkstra_distance.R** computes Dijkstra distance map and returns a **dijkstra.rda** object.

**Cherepakha.R** computes the track and returns its logs (stored in **logs/** directory).

**cherepakha_fig1.R** draws Fig.1 based on the logs

**random_map_generator.R** generates a random map which can be used to test **dijkstra_distance.R**
